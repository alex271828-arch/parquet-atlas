"""Reuse numerical linear-filter ingredients; never cache rejection decisions.

An affine system depends only on the ordered non-triangular faces and vertex
count. With that system fixed, each face contributes the same metric rows in
every child/sibling fragment. These caches avoid rebuilding those ingredients.
All certificates still go through the independent integer-interval verifier.
"""
from collections import Counter, OrderedDict
from itertools import combinations, combinations_with_replacement

from .linear_probe import np, null_space, finite


class ArrayCache:
    """Bound array storage and entry count; eviction only costs recomputation."""

    def __init__(self, byte_limit, entry_limit):
        self.byte_limit = byte_limit
        self.entry_limit = entry_limit
        self.size = 0
        self.data = OrderedDict()

    def get(self, key):
        item = self.data.get(key)
        if item is not None:
            self.data.move_to_end(key)
            return item[0]
        return None

    def put(self, key, value):
        size = sum(x.nbytes for x in value if isinstance(x, np.ndarray))
        if size > self.byte_limit or self.entry_limit <= 0:
            return
        if key in self.data:
            self.size -= self.data.pop(key)[1]
        while self.data and (self.size + size > self.byte_limit
                             or len(self.data) >= self.entry_limit):
            self.size -= self.data.popitem(last=False)[1][1]
        self.data[key] = (value, size)
        self.size += size


class Builder:
    def __init__(self, reuse=True, kernel_bytes=16*1024*1024,
                 block_bytes=48*1024*1024):
        self.reuse = reuse
        self.kernels = ArrayCache(kernel_bytes, 128)
        self.blocks = ArrayCache(block_bytes, 4096)
        self.stats = Counter()
        self.serial = 0

    def __call__(self, faces):
        self.stats['calls'] += 1
        n = max(v for f in faces for v in f) + 1
        # Exact row order and labels matter. No isomorphism assumptions.
        key = (n, tuple(tuple(f) for f in faces if len(f) > 3))
        kernel = self.kernels.get(key) if self.reuse else None
        if kernel is None:
            self.stats['affine_misses'] += 1
            rows = []
            for f in key[1]:
                a = 1 + 2*np.cos(2*np.pi/len(f))
                for k in range(len(f)-3):
                    row = np.zeros(n)
                    for j, c in enumerate((-1, a, -a, 1)):
                        row[f[k+j]] = c
                    rows.append(row[1:])
            A = np.array(rows).reshape((-1, n-1))
            B = finite(null_space(A, rcond=1e-11))
            d = B.shape[1]
            P = np.vstack((np.zeros((1, d)), B))
            pairs = list(combinations_with_replacement(range(d), 2))
            u = np.array([p[0] for p in pairs], dtype=int)
            v = np.array([p[1] for p in pairs], dtype=int)
            multiplier = np.where(u == v, 1, 2)
            self.serial += 1
            kernel = (A, B, P, u, v, multiplier, self.serial)
            for array in kernel[:-1]:
                array.flags.writeable = False
            if self.reuse:
                self.kernels.put(key, kernel)
        else:
            self.stats['affine_hits'] += 1
        A, B, P, u, v, multiplier, token = kernel
        blocks, bounds, equations = [], [], []
        for fi, face in enumerate(faces):
            f = tuple(face)
            # Unique tokens prevent using a block with a different basis, even
            # after the corresponding affine system was evicted/reconstructed.
            blockkey = (token, f)
            block = self.blocks.get(blockkey) if self.reuse else None
            if block is None:
                self.stats['face_misses'] += 1
                ij = np.array(list(combinations(range(len(f)), 2)), dtype=int)
                vertices = np.array(f)
                delta = P[vertices[ij[:, 0]]] - P[vertices[ij[:, 1]]]
                C = delta[:, u]*delta[:, v]*multiplier
                b = (np.sin(np.pi*(ij[:, 1]-ij[:, 0])/len(f))
                     / np.sin(np.pi/len(f)))**2
                block = (C, b, ij)
                for array in block:
                    array.flags.writeable = False
                if self.reuse:
                    self.blocks.put(blockkey, block)
            else:
                self.stats['face_hits'] += 1
            C, b, ij = block
            blocks.append(C)
            bounds.append(b)
            equations.extend((fi, int(i), int(j)) for i, j in ij)
        return (A, B, np.concatenate(blocks), np.concatenate(bounds), equations,
                list(zip(map(int, u), map(int, v))))


build = Builder()

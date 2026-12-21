"""Stream all ordinary generator placements and test unions to test-metrics.js.

Run from the atlas directory.
    python3 -B build/test-metrics.py | node build/test-metrics.js
"""
import json
import random
from hosts import build_hosts
from routes import Routes
from algebra import bit_indices

routes = Routes()
random.seed(12452)
for name, host in build_hosts().items():
    print(json.dumps(dict(host=name, normals=host['normals'], edges=host['edges'])))
    for block_id, (block, row) in enumerate(zip(routes.a.blocks, routes.data, strict=True), 1):
        if block['mode'] == 'exceptional':
            continue
        for cap, permanent, packets in row.get(host['source'], []):
            sites = list(zip(bit_indices(cap), packets, strict=True))
            gens = sorted(g for g in block['gen'] if not g & ~cap)
            assert gens
            masks = set(gens)
            masks.add(cap)
            if len(gens) <= 5:
                for g in gens:
                    masks.update([m | g for m in masks])
            else:
                for _ in range(3):
                    m = 0
                    for g in random.sample(gens, random.randint(2, len(gens) - 1)):
                        m |= g
                    masks.add(m)
            for mask in sorted(masks):
                active = permanent | sum(p for j, p in sites if mask >> j & 1)
                assert not active & ~host['mask']
                print(json.dumps([block_id, mask, list(bit_indices(active))]))
print('"complete"')

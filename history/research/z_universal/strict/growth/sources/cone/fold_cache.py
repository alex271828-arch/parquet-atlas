"""Transfer exact fold coordinates across maps. Every proposal is fully verified.

Use one FoldCache per worker. After finish12.boxes, pass fans and the cosine
estimates from line[4:] to cache.solve(). The output (cert, flat_edges) is
identical in format to pentagon_links.suggest and pentagon_links.verify.
A failure to suggest a witness is never an exclusion.
"""
from collections import Counter
from math import sqrt
from pathlib import Path
import sys

GROWTH = Path(__file__).resolve().parents[2]
if str(GROWTH) not in sys.path:
    sys.path.insert(0, str(GROWTH))
import pentagon_links as links

SINE = {'3': sqrt(.75), '4': 1., '5': sqrt((5+sqrt(5))/8), '6': sqrt(.75)}


def scaled(fans, start):
    y = [None]*len(start)
    for word, rays in fans:
        for j,e in enumerate(rays):
            y[e] = SINE[word[j-1]]*SINE[word[j]]*start[e]
    return y


class FoldCache:
    """No preloaded values. Copies of an exact field can supply subsets of its palette."""
    def __init__(self):
        self.tables = {}
        self.count = Counter()

    def _remember(self, cert, n):
        has_p = len(cert['values']) - n
        prefix = cert['values'][:has_p]
        lo = int(cert['interval'][0]) / 10**70
        key = (tuple(cert['polynomial']), round(lo, 10), bool(has_p))
        header = {k: v for k,v in cert.items() if k != 'values'}
        _, _, values = self.tables.setdefault(key, (header, prefix, {}))
        for t in cert['values'][has_p:]:
            # Approximate lookup only. Round-off can at worst force a new solve.
            y = sum(v*lo**i for i,v in enumerate(t[:-1])) / t[-1]
            values[round(10000*y)] = t

    def lookup(self, fans, start):
        """Return a checked pair or None, without starting a nonlinear solve."""
        if not self.tables:
            return None
        has_p = any('5' in word for word,rays in fans)
        estimates = scaled(fans, start)
        keys = [round(10000*y) for y in estimates]
        signature = set(keys)
        for (h,root,p), (header,prefix,values) in reversed(self.tables.items()):
            if has_p != p:
                continue
            get = values.get
            # Neighboring buckets handle a true value near a rounding boundary.
            subst = {k:get(k) or get(k-1) or get(k+1) for k in signature}
            if not all(subst.values()):
                continue
            cert = dict(header, values=prefix+[subst[k] for k in keys])
            try:
                flat = links.verify(fans, len(start), cert)
            except (ArithmeticError, AssertionError, ValueError, StopIteration):
                self.count['failed_transfer'] += 1
                continue
            self.count['transferred'] += 1
            return cert,flat
        return None

    def solve(self, fans, start):
        result = self.lookup(fans,start)
        if result is not None:
            return result
        self.count['suggest'] += 1
        cert = links.suggest(fans,start)
        flat = links.verify(fans,len(start),cert)
        self._remember(cert,len(start))
        return cert,flat

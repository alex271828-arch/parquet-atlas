"""Optional exact proposal before interval solving. A miss has no mathematical force.

Use cache.predict(fans, ne) before asking for boxes. A hit returns (cert, flat)
already verified by pentagon_links.verify. For a miss run the ordinary interval
solver, then cache.solve(fans, start) on any unresolved row to teach new stars.
"""
from collections import defaultdict

if __package__:
    from .fold_cache import FoldCache, links
else:
    from fold_cache import FoldCache, links


class StarCache(FoldCache):
    def __init__(self):
        super().__init__()
        self.rows = {}

    def learn(self,fans,ne,cert):
        """The data learned here only suggest witnesses. Verify on every use."""
        h = tuple(cert['polynomial'])
        root = round(int(cert['interval'][0])/10**70,10)
        p = len(cert['values'])-ne
        prefix = cert['values'][:p]
        values = list(map(tuple,cert['values'][p:]))
        header = {k:v for k,v in cert.items() if k!='values'}
        _,_,rows = self.rows.setdefault((h,root,bool(p)),(header,prefix,defaultdict(set)))
        for w,rays in fans:
            q = tuple(values[e] for e in rays)
            for word,entries in ((w,q),(w[::-1],q[:1]+q[:0:-1])):
                for j in range(len(w)):
                    rows[word[j:]+word[:j]].add(entries[j:]+entries[:j])

    def solve(self,fans,start):
        cert,flat = super().solve(fans,start)
        self.learn(fans,len(start),cert)
        return cert,flat

    def predict(self,fans,ne,budget=32):
        p = any('5' in word for word,_ in fans)
        for (_,_,has_p),(header,prefix,rows) in reversed(self.rows.items()):
            if p!=has_p or not all(w in rows for w,_ in fans):
                continue
            todo = [(rays,rows[w]) for w,rays in fans]
            left = budget

            def assign(todo,values):
                nonlocal left
                if left<=0:
                    return
                left-=1
                while todo:
                    rest = []
                    for rays,candidates in todo:
                        choices = [t for t in candidates if all(
                            values[e] is None or values[e]==a for e,a in zip(rays,t))]
                        if not choices:
                            return
                        if len(choices)==1:
                            for e,a in zip(rays,choices[0]):
                                values[e]=a
                        else:
                            rest.append((rays,choices))
                    if len(rest)==len(todo):
                        break
                    todo=rest
                if todo:
                    rest.sort(key=lambda r:len(r[1]))
                    rays,choices=rest[0]
                    for t in sorted(choices):
                        v = values.copy()
                        for e,a in zip(rays,t):
                            v[e]=a
                        result = assign(rest[1:],v)
                        if result is not None:
                            return result
                    return
                if None in values:
                    return
                cert = dict(header,values=prefix+list(map(list,values)))
                try:
                    return cert,links.verify(fans,ne,cert)
                except (ArithmeticError, AssertionError, ValueError, StopIteration):
                    self.count['failed_prediction']+=1

            result=assign(todo,[None]*ne)
            if result is not None:
                self.count['predicted']+=1
                return result
        return None

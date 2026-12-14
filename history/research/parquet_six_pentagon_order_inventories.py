"""All-orders face inventories in the six-pentagon catalogue-complement test.

For each cyclic belt add the number of vertices, residual curvature, rectangle
corners and 120-degree corners at its five vertices, charging 1/k of each
quantity at a vertex meeting k pentagons. The total across all six pentagons
is integral. At a marked trapezoid the visible pentagons match its complete
traces and its four ordinary corners are counted directly. The remaining
ordinary vertices consume at most twelve units of residual curvature.
This integer projection retains every possible face inventory. No assumption
of five distinct exterior vertices on a rooted collar is used.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
import json

from parquet_six_pentagon_collar_profiles import Inventory, residual
from parquet_small_z_shared_stars import descriptions


def coordinates(profiles,stars):
    return [tuple(sum(6*quantity//stars[v].count(5) for v,quantity in feature)
                  for feature in (
                      [(v,1) for v in row],
                      [(v,residual(stars[v])) for v in row],
                      [(v,stars[v].count(4)) for v in row],
                      [(v,stars[v].count(6)) for v in row]))
            for row in profiles]


class Projection:
    def __init__(self, inventory, reserve=0):
        self.inv=inventory
        self.reserve=reserve
        self.credit=coordinates(inventory.profiles,inventory.stars)
        self.all=tuple(sorted(set(self.credit)))
        opts={(inventory.res[v],inventory.stars[v].count(4),inventory.stars[v].count(6))
              for v in inventory.ordinary}
        self.ordinary=defaultdict(set)
        sums={(0,0,0)}
        for ordinary_count in range(13):
            for residual,right,obtuse in sums:
                self.ordinary[residual].add((ordinary_count,right,obtuse))
            sums={(s+x,r+y,o+z) for s,r,o in sums for x,y,z in opts if s+x<=12}

    @cache
    def totals(self,menus):
        if not menus:
            return frozenset([(0,0,0,0)])
        prefix=self.totals(menus[:-1])
        return frozenset((v+a,s+b,r+c,o+d) for v,s,r,o in prefix
                         for a,b,c,d in menus[-1] if s+b<=72)

    def candidates(self,menus,root):
        # Combining unrestricted menus first enables reuse across marked roots.
        order=tuple(sorted(menus,key=lambda x:(-len(x),x)))
        sums=self.totals(order)
        s0=sum(self.inv.res[i] for i in root)
        r0=sum(self.inv.stars[i].count(4) for i in root)
        o0=sum(self.inv.stars[i].count(6) for i in root)
        out=set()
        for pv,ps,pr,po in sums:
            if pv%6 or ps%6 or pr%6 or po%6:
                continue
            remaining=12-s0-ps//6
            for count,r,o in self.ordinary[remaining]:
                n=pv//6+len(root)+count
                right=r+r0+pr//6
                obtuse=o+o0+po//6
                if right%4 or obtuse%2:
                    continue
                rect,b=right//4,obtuse//2
                t=2*n-22-2*(rect+b)
                if t>=0 and b>=2:
                    out.add((n,t,rect,b))
        return out

    def solve(self, target=None):
        # Distinct P faces can have the same projected credit. Force one
        # selected credit and calculate admissible inventory for that mark.
        fixed=defaultdict(set)
        for c in self.all:
            for key in self.candidates([self.all]*5+[(c,)],[]):
                fixed[key].add(c)
        by_key=defaultdict(set)
        for i,(menus,root,minima,labels) in enumerate(self.inv.inputs):
            if len(menus)!=6 or not all(menus):
                continue
            credits=[tuple(sorted({self.credit[k] for k in menu})) for menu in menus]
            for n,t,r,b in self.candidates(credits,root):
                if target and (n,t,r,b)!=target:
                    continue
                if t<minima['T'] or r<minima['R']:
                    continue
                for z in range(max(2,minima['Z']),b-minima['A']+1):
                    if (z==2 and not self.inv.pair_ok[i]) or (z==3 and not self.inv.triple_ok[i]):
                        continue
                    by_key[n,(t,r,b-z,z)].add(i)
        # All other trapezoids seen at a corner or along an edge must
        # themselves be admissible at this same inventory.
        offers=[descriptions(*word) for word in self.inv.words]
        @cache
        def supported(words):
            current=set(words)
            while current:
                given=set().union(*(set(offers[i][0]) for i in current))
                after={i for i in current if set(offers[i][1])<=given}
                if current==after:
                    break
                current=after
            return tuple(sorted(current))

        output=defaultdict(lambda:dict(inventory_domains=[],roots=defaultdict(set)))
        for (n,totals),marks in sorted(by_key.items()):
            marks=supported(tuple(sorted(marks)))
            if not marks:
                continue
            t,r,a,z=totals
            phi=fixed[n,t,r,a+z]
            belts=[k for k,p in self.inv.belt_profile.items() if self.credit[p] in phi]
            if not belts:
                continue
            star_limits=[]
            degree_five=(3,3,3,3,5)
            histogram={3:3*t+2*(a+z),4:4*r,5:30,6:2*(a+z)}
            for i,star in enumerate(self.inv.stars):
                # Six separate pentagons each own a distinct 33335 star
                # under the independently checked Q932 exclusion.
                reserve=0 if star==degree_five else self.reserve
                limit=min([n-reserve]+[(histogram[label]-reserve*degree_five.count(label))//k
                                  for label,k in Counter(star).items()])
                if self.inv.res[i]:
                    limit=min(limit,12//self.inv.res[i])
                if limit>0:
                    star_limits.append([star,limit])
            out=output[n]
            out['inventory_domains'].append(dict(TRAZ=totals,pentagon_belts=sorted(belts),
                                                  vertex_star_maxima=star_limits))
            for i in marks:
                out['roots'][i].add(totals)
        return [dict(vertices=n,projection='weighted vertex, residual, right and obtuse corner totals',
                     excluded_q932=bool(self.reserve),
                     inventory_domains=out['inventory_domains'],
                     root_face_inventories=[dict(ring=self.inv.words[i][0],word=self.inv.words[i][1],
                        TRAZ=sorted(counts)) for i,counts in sorted(out['roots'].items())],
                     possible_root_words=[self.inv.words[i] for i in sorted(out['roots'])])
                for n in range(4,43) for out in (output[n],)]


def validate_subset(coarse,refined):
    by_order={row['vertices']:row for row in coarse}
    def root_keys(rec):
        return {(tuple(map(tuple,g['ring'])),g['word'],tuple(t))
                for g in rec['root_face_inventories'] for t in g['TRAZ']}
    for r in refined:
        row=by_order.get(r['vertices'],dict(root_face_inventories=[],inventory_domains=[]))
        if not root_keys(r)<=root_keys(row):
            raise ValueError(f"Projected inventory lost a stronger-filter root at order {r['vertices']}")
        menus={tuple(g['TRAZ']):g for g in row['inventory_domains']}
        for g in r.get('inventory_domains',()):
            large=menus[tuple(g['TRAZ'])]
            if not set(g['pentagon_belts'])<=set(large['pentagon_belts']):
                raise ValueError('Pentagon menu lost a belt')
            limits={tuple(s):c for s,c in large['vertex_star_maxima']}
            if any(c>limits.get(tuple(s),0) for s,c in g['vertex_star_maxima']):
                raise ValueError('Vertex ceiling inconsistent')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',required=True)
    ap.add_argument('--validate-subset',nargs='*',default=[])
    ap.add_argument('--exclude-q932',action='store_true')
    args=ap.parse_args()
    scheme=Projection(Inventory(args.exclude_q932),6 if args.exclude_q932 else 0)
    rows=scheme.solve()
    for path in args.validate_subset:
        with open(path) as f:
            validate_subset(rows,json.load(f))
    with open(args.output,'w') as f:
        json.dump(rows,f,separators=(',',':'))
        f.write('\n')
    print([(r['vertices'],len(r['inventory_domains']),len(r['possible_root_words'])) for r in rows])


if __name__=='__main__':
    main()

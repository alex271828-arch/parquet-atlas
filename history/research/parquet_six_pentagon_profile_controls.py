"""Check the inventory projections on every archived six-pentagon trapezoid map.

For an individual control the actual Z words and P belts replace the residual
open libraries. The same arithmetic projection then must recover the actual
inventory at every possible marked trapezoid and include the six known
pentagon belts in the proposed incremental-search menu.
"""
import argparse
from collections import Counter
from functools import cache
import json

from parquet_site_hull_catalogue import load_catalogue
from parquet_small_z_five_controls import marks
from parquet_small_z_pentagon_frontier import orientations, partial_pentagons
from parquet_small_z_shared_stars import ID
from parquet_six_pentagon_collar_profiles import Inventory, canonical, shape
from parquet_six_pentagon_order_inventories import Projection


def check(uid,fs,check_joint=False):
    symbols={60:3,90:4,108:5,120:6}
    fs=[(tuple(vs),tuple(symbols[a] for a in w)) for vs,w in fs]
    fc=Counter(shape(w) for vs,w in fs)
    if not fc['Z']:
        return None
    roots=set()
    zw=iter(marks(fs,only_five=False))
    for r,words in zw:
        # An actual belt is given by either orientation. Keeping only one
        # rooted reading exercises the reflection handling in the projection.
        next(zw)
        roots.add((r,''.join(str(ID[w]) for w in words)))
    prows={}
    for i,traces in partial_pentagons(fs):
        assert all(done for l,r,done in traces)
        ring=tuple(l for l,r,done in traces)
        name=str(i)
        prows[name]=dict(id=name,fans=ring,closure_status='open')
    n=len({v for vs,w in fs for v in vs})
    traz=tuple(fc[k] for k in 'TRAZ')
    geometry=Inventory(False,prows,roots)
    proj=Projection(geometry)
    try:
        rows=proj.solve((n,fc['T'],fc['R'],fc['A']+fc['Z']))
        row=next(record for record in rows if record['vertices']==n)
        if check_joint:
            joint=geometry.run(n)
    finally:
        # The @cache instance methods must release completed controls.
        proj.totals.cache_clear()
        geometry.ordinary_completions.cache_clear()
    def verify(row):
        survived={(tuple(map(tuple,y['ring'])),y['word']) for y in row['root_face_inventories']
                  if traz in map(tuple,y['TRAZ'])}
        if not roots<=survived:
            raise ValueError((uid,roots-survived))
        d,=[x for x in row['inventory_domains'] if tuple(x['TRAZ'])==traz]
        assert set(prows)<=set(d['pentagon_belts']),uid
        limits={tuple(st):mx for st,mx in d['vertex_star_maxima']}
        from parquet_f_cap_witnesses import oriented_faces
        oriented=oriented_faces(fs)
        stars={}
        for ring,w in oriented:
            for j,v in enumerate(ring):
                stars.setdefault(v,{})[ring[j-1]]=(ring[(j+1)%len(ring)],w[j])
        seen=Counter()
        for arcs in stars.values():
            current=next(iter(arcs));star=[]
            for _ in arcs:
                current,a=arcs[current];star.append(a)
            seen[canonical(star)]+=1
        assert all(limits.get(st,0)>=q for st,q in seen.items()),uid
    verify(row)
    if check_joint:
        verify(joint)
    return len(roots)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--joint-limit',type=int,default=0,help='also run full joint histogram controls at or below this vertex count')
    ap.add_argument('--output')
    args=ap.parse_args()
    totals=Counter()
    maps=load_catalogue(6)
    for uid,fs in maps.items():
        joint=len({v for vs,w in fs for v in vs})<=args.joint_limit
        result=check(uid,fs,joint)
        if result:
            totals['maps']+=1
            totals['joint_maps']+=joint
            totals['marked_words']+=result
    print(dict(totals))
    if args.output:
        with open(args.output,'w') as f:
            json.dump(totals,f,indent=2)


if __name__=='__main__':
    main()

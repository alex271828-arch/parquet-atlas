"""Check one simultaneous assignment of outer-vertex links at each exact layer.

The B link checker uses an angular and edge-word superset of the Pass 5
budget. Failure even in the larger set excludes a Pass 5 completion.
"""
from fractions import Fraction
from flint import ctx
from parquet_c5_five_rims import OUT,load,save,Belt,ADJACENT,LABELS
from parquet_c5_five_anchor_growth import LEN,EXACT,layer
from parquet_sixty_54444_first_cycle import link_system,PAIRS,LABELS as OUTER

def run():
    assert ADJACENT<=PAIRS and set(LABELS)<=set(OUTER)
    full=load(LEN);exact=load(EXACT);reports=[]
    for row,group in zip(full,exact,strict=True):
        assert row['number']==group['number']
        if not group['groups']:continue
        r=tuple(map(tuple,row['ring']));b=Belt(r)
        for g in group['groups']:
            for pp,cp in g['layers']:
                pp,cp=map(tuple,(tuple(map(tuple,pp)),tuple(map(tuple,cp))))
                for a in (row['anchors'][i] for i in g['anchors']):
                    for l in a['layers']:
                        if layer(l)!=(pp,cp):continue
                        ee,cc=[tuple(map(tuple,v)) for v in l]
                        hs=b.hinges(((0,1),),tuple(map(Fraction,a['parameter'])))
                        p=()
                        for j,choices in enumerate(b.stations):
                            c=cc[(j+1)%len(cc)]
                            p+=next(z[-1] for z in choices if z[:3]==(cc[j],ee[j],c))
                        cyclic,_,menu=link_system(hs,both_flanks=True,with_menu=True,finite=True)
                        reports.append(dict(number=row['number'],parameter=a['parameter'],outer_fans=p,
                                            menu_sizes=[len(menu(v)) for v in p],possible=cyclic(p)))
    save(OUT/'parquet-c5-five-anchored-rim-cycle.json.gz',reports)
    print(len(reports),sum(r['possible'] for r in reports))
if __name__=='__main__':
    with ctx.workprec(160):run()

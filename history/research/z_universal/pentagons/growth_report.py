"""Summarize the prefix experiment. Run from the project root."""
import csv, json, statistics
from pathlib import Path

directory=Path('output/z-universal/pentagons/growth')
report={}
for v,p,c,q in [(60,12,0,-1),(56,11,0,-1),(54,12,6,15)]:
    info=report[v]=dict(P=p,point_contacts=c,quadrangles='any' if q==-1 else q)
    for mode in ['local','regions']:
        name=mode+str(v)+'.csv'
        exact=list(csv.DictReader((directory/('depth7'+name)).open()))
        assert len(exact)==7
        children=[int(r['children']) for r in exact]
        assert [int(r['parents']) for r in exact]==[1]+children[:-1]
        trials={}
        for r in csv.DictReader((directory/name).open()):
            if float(r['weight'])==1 and int(r['depth'])<7:
                assert children[int(r['depth'])]==int(r['children'])
            trials[r['trial']]=r
        assert len(trials)==8
        nodes=[float(r['nodes']) for r in trials.values()]
        info[mode]=dict(exact_children=children,seconds=float(exact[-1]['cpu']),
            sampled=dict(trials=len(nodes),width=512,through_depth=27,
                         early_extinctions=sum(int(r['depth'])<27 for r in trials.values()),
                         cumulative_nodes_min=min(nodes),cumulative_nodes_median=statistics.median(nodes),
                         cumulative_nodes_max=max(nodes)))
print(json.dumps(report,indent=2))

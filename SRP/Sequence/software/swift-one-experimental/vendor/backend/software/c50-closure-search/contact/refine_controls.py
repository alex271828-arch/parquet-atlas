"""Try narrower regular boxes only at new-chart controls that remained unresolved."""
import argparse,json
from pathlib import Path
from flint import arb,ctx
from search import digest
from disk import equations
import probe
def main(a):
    raw=a.source.read_bytes();d=json.loads(raw);out=[];probe.evaluate=equations
    for row in d['rows']:
        branches=row.get('branches',[])
        if any(b['isolation'] for b in branches) or not branches:continue
        xs=list(map(arb,row['compact']));success=None;reasons=[]
        for b in branches:
            try:
                f,j=probe.jq(xs,row['charts'],b['word']);reasons.append(str(j.det()))
            except (ValueError,ZeroDivisionError) as exc:reasons.append(str(exc));continue
            p=probe.prove([x.mid() for x in xs],row['charts'],b['word'],(85,95,110,120))
            if p:
                box=[arb(z)+arb(0,arb((1,-p['radius_power']))) for z in p['center']]
                if all(y.contains(x) for x,y in zip(xs,box)):success=p;break
        out.append(dict(index=row['index'],isolation=success,jacobian_checks=reasons))
    result=dict(scope='New local probes on the residual signed controls only. Singular charts stay open.',parent_sha256=digest(raw),
                extra_regular=sum(r['isolation'] is not None for r in out),rows=out)
    with a.out.open('x') as f:json.dump(result,f,indent=2)
    print(result['extra_regular'],len(out))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path)
    with ctx.workprec(248):main(p.parse_args())

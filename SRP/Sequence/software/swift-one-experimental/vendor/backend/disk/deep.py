"""Search larger balanced disks that a two-hinge construction can extend to the body."""
from time import monotonic


def solve(source,out,workers=4,*,max_depth=28,seconds=None):
    from .engine import solve as cover
    result=cover(source,out,workers,depth=max_depth,seconds=1200 if seconds is None else seconds,
                 max_rows=600000,wider=True)
    if result.get('status')=='unsupported':
        result.update(complete=False,accepted_count=None,realizations=[],pending=None,evidence=['unsupported.json'])
    result['route']='wider disk with two hinges, local third coordinates and same-hinge companion checks'
    return result


def proposals(faces):
    from plans import complete_plans,signature
    # Each proposed disk must reach the entire body. Inclusion minimality, the
    # dimensions and caps below affect only chart selection, never exclusion.
    raw=list(complete_plans(faces,max_faces=23,max_spheres=9))
    sets={frozenset(p['face_ids']) for p,_,_ in raw}
    minimal={u for u in sets if not any(v<u for v in sets)}
    seen=set()
    for p,_,_ in raw:
        disk=frozenset(p['face_ids'])
        if disk not in minimal:continue
        steps=p['schedule']['witness']['steps']
        if len(disk)<=21 and sum(s['op']=='three_spheres' for s in steps)<=7:continue
        key=(disk,signature(p))
        if key not in seen:
            seen.add(key)
            yield p


def pilot(lib,program,workers,screen,*,refine=False):
    """Estimate subdivision work; the exhaustive search discards this sample."""
    import numpy as np
    rng=np.random.default_rng(2513 if refine else 551)
    limit=64 if refine else 24
    horizon=14 if refine else 12
    rows=np.array([[i,j,0,0,1] for i in range(2) for j in range(2)],np.uint64)
    child=np.array([[0,0],[0,1],[1,0],[1,1]],np.uint64)
    scale=1.;cost=0.
    for depth in range(1,horizon+1):
        if len(rows)>limit:
            scale*=len(rows)/limit
            rows=rows[rng.choice(len(rows),limit,replace=False)]
        rows=np.repeat(rows,4,axis=0)
        rows[:,2:4]=2*rows[:,2:4]+np.tile(child,(len(rows)//4,1))
        screen(lib,program,rows,depth,workers)
        rows=rows[rows[:,4]!=0]
        cost+=(depth-1)*scale*len(rows)
        if not len(rows):break
    return cost/horizon if refine else cost/depth


def choose(faces,lib,workers,screen,register,circuit,unsupported):
    from plans import signature
    ranked=[];table=[];start=monotonic()
    for number,p in enumerate(proposals(faces)):
        try:program,bits=register(lib,p,tracked=0)
        except unsupported:continue
        cost=pilot(lib,program,workers,screen)
        table.append(dict(proposal=number,axes=signature(p),disk_faces=len(p['face_ids']),estimated_work=cost))
        ranked.append((cost,number,program,bits,p))
    # Measure the three strongest candidates with the auxiliary height rule
    # enabled; their ordinary chart rankings need not agree at a tangent.
    finalists=[]
    for _,number,program,bits,p in sorted(ranked)[:3]:
        cost=pilot(lib,program,workers,screen,refine=True)
        finalists.append((cost,number,program,bits,p))
        next(row for row in table if row['proposal']==number)['height_estimated_work']=cost
    remaining=sorted(ranked)[len(finalists):]
    for cost,number,program,bits,p in sorted(finalists)+remaining:
        geometry=circuit(p)
        if geometry is not None:
            selection=dict(scope='Pilot scores select a chart only. Coverage starts from both entire fold circles.',
                           selected=number,pilot_seconds=monotonic()-start,compiled_pilots=len(table),results=table)
            return program,bits,p,geometry,selection
    return None

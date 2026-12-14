"""Generate all closed marked sphere candidates for a fixed face inventory via collars.

Enumerate local facet collars first, then global integer inventories, then sew
the surviving inventories. Time and search limits always produce an open status.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from collars import CollarTable, WORDS, LABELS, HERE, diagram, pack, propagate
from eight_tri_glue import glue
from eight_neighborhood import flags, rot
from compare_frozen import canonical_traversal


def output_map(surface):
    faces=[]
    colored=[]
    for vertices,labels in surface:
        n=len(labels)
        kind='P' if n==5 else 'T' if n==3 else 'R' if labels[0]==4 else 'A' if labels[0]==labels[2] else 'Z'
        faces.append(dict(type=kind,vertices=vertices,angles=[LABELS[a] for a in labels]))
        colored.append((vertices,[4*'TRAZP'.index(kind)+(3,4,5,6).index(a) for a in labels]))
    # Reproduce the native rare-dart canonical ID exactly.
    code=b''.join(bytes([color])+(a+1).to_bytes(2,'big')+(b+1).to_bytes(2,'big')
                  for color,a,b in canonical_traversal(colored,rare=True))
    return dict(id=sha256(code).hexdigest(),canonical_code=code.hex(),faces=faces)


def register_surface(maps, surface):
    """Store a new canonical map; identical digests must have identical traversals."""
    key=surface['id']
    if key in maps:
        if maps[key]['canonical_code']!=surface['canonical_code']:
            raise RuntimeError('different canonical maps have the same digest')
        return False
    maps[key]=surface
    return True


def neighborhood_affordable(rows):
    """Count three-step paths by endpoint signature, before materializing any."""
    tiles=flags(rows)
    sources=[(t[0][0],rot(t[-1][0])) for t in tiles]
    targets=[(rot(t[0][0]),t[1][0]) for t in tiles]
    paths=[1]*len(tiles)
    for _ in range(3):
        totals=defaultdict(int)
        for src,n in zip(sources,paths):totals[src]+=n
        paths=[totals[dest] for dest in targets]
    return sum(paths)<=10_000_000

def angular_fixed_point(rows,bins,deadline):
    def key(rs):return sum(m.bit_count() for r in rs for m in r['edge_cells'])
    while True:
        if monotonic()>=deadline:raise TimeoutError('angular cell propagation time limit')
        old=key(rows)
        D={tuple(tuple(LABELS[int(c)] for c in s) for s in row['fans']):row['edge_cells'] for row in rows}
        rings=sorted(D,key=lambda r:-len(r))
        D,_=diagram(rings,bins,sum(len(r)==5 for r in rings),initial=D)
        rows=pack(D)
        if not neighborhood_affordable(rows):return rows,None
        rows,_,pairs=propagate(rows,collect_pairs=True)
        if key(rows)==old:return rows,pairs


def candidates(inventory, *, bins=128,row_limit=4000,seconds=30,node_limit=200000):
    """Return canonical marked surfaces, with exhausted=False on any unfinished branch."""
    from collar_inventory import inventories, face_type
    if set(inventory)-set(WORDS) or any(type(v)!=int or v<0 for v in inventory.values()):
        raise ValueError('inventory counts must be nonnegative integers from T,R,A,Z,P')
    if bins<2 or row_limit<1 or seconds<=0 or node_limit<1:
        raise ValueError('invalid search controls')
    budget={k:inventory[k] for k in WORDS if inventory.get(k,0)}
    started=monotonic();deadline=started+seconds
    darts=sum(len(WORDS[k])*v for k,v in budget.items())
    v=2+darts//2-sum(budget.values())
    data=dict(vertices=v,inventory=budget,exhausted=False,surfaces=[],stage_counts={},branches=[])
    if darts%2 or not 4<=v<=60 or budget.get('P',0)>12 or 2*darts<6*v or darts>5*v or len(budget)==0:
        data.update(exhausted=True,reason='Euler, valence or curvature bound')
        return data
    known={}
    try:
        tab=CollarTable(budget)
        typed=[]
        for item in tab.enumerate(deadline):
            if len(typed)>=row_limit:raise TimeoutError('angular collar count limit')
            typed.append(item)
        ranks=dict((r,k) for k,r in typed)
        rings=sorted(ranks,key=lambda r:-len(r))
        D,_=diagram(rings,bins,sum(len(r)==5 for r in rings))
        rows=pack(D)
        data['stage_counts']=dict(oriented_stars=len(tab.stars),angular=dict(Counter(ranks.values())),
                                  whole_face_fold=dict(Counter(ranks[r] for r in D)))
        singleton=[k for k,n in budget.items() if n==1]
        seed=min(singleton,key=lambda k:sum(face_type(r['fans'])==k for r in rows)) if singleton else None
        cases=[r for r in rows if face_type(r['fans'])==seed] if seed else [None]
        with TemporaryDirectory() as work:
            folder=Path(work);exe=folder/'search'
            subprocess.run(['c++','-O3','-std=c++17',HERE.parent/'z_core_pilot/eight_tri_glue.cpp','-o',exe],check=True)
            for fixed in cases:
                inp=[r for r in rows if face_type(r['fans'])!=seed or r==fixed]
                kept,pairs=angular_fixed_point(inp,bins,deadline)
                branch=dict(seed_kind=seed,seed=fixed['fans'] if fixed else None,
                            available_collars=len(kept),integral=0,ring_survivors=0,gluings=[])
                data['branches'].append(branch)
                if pairs is None:branch['edge_matching']='signed endpoint counts by connected fold masks'
                def visit(mult):
                    branch['integral']+=1
                    vector=[(kept[i]['fans'],n) for i,n in mult]
                    if monotonic()>=deadline:
                        branch['pending_inventory']=vector
                        raise TimeoutError('gluing wall-clock limit')
                    # Work only on positively used collars; a lost collar excludes the inventory.
                    selected=[kept[i] for i,n in mult]
                    if neighborhood_affordable(selected):
                        if len(propagate(selected)[0])!=len(selected):return
                    else:
                        branch['ring_tests_skipped']=branch.get('ring_tests_skipped',0)+1
                    branch['ring_survivors']+=1
                    root=next((i for i,(j,n) in enumerate(mult) if kept[j]['fans']==branch['seed']),0)
                    ans=glue(kept,dict(mult),exe,node_limit,folder,root=root,vertices=v)
                    branch['gluings'].append(dict(inventory=vector,
                                                  nodes=ans['states'],rooted=ans['rooted'],
                                                  marked_maps=len(ans['maps']),exhausted=ans['exhausted']))
                    for surface in ans['maps']:
                        register_surface(known,output_map(surface))
                    if not ans['exhausted']:raise TimeoutError('gluing node limit')
                count=inventories(kept,pairs,budget,v,max(0,deadline-monotonic()),visit=visit)
                if not count['exhausted']:
                    branch['last_solver_status']=count['last_solver_status']
                    raise TimeoutError('integer inventory search incomplete')
        data['exhausted']=True
    except TimeoutError as e:
        data['reason']=str(e)
    data['surfaces']=[known[k] for k in sorted(known)]
    data['seconds']=round(monotonic()-started,3)
    return data


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    for k in WORDS:p.add_argument('--'+k,type=int,default=0)
    p.add_argument('--bins',type=int,default=128);p.add_argument('--seconds',type=float,default=30)
    p.add_argument('--row-limit',type=int,default=4000);p.add_argument('--node-limit',type=int,default=200000)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    r=candidates({k:getattr(a,k) for k in WORDS},bins=a.bins,row_limit=a.row_limit,seconds=a.seconds,node_limit=a.node_limit)
    a.output.write_text(json.dumps(r,indent=2)+'\n')
    print('closed marked maps',len(r['surfaces']),'exhausted',r['exhausted'],'seconds',r.get('seconds',0),flush=True)
    if not r['exhausted']:raise SystemExit(2)

"""Enumerate disk completions at fixed order and inventory in the six-P residual.

Every unregistered map with a trapezoid supplies an oriented root Z. Adding
one face along a boundary edge enumerates all possible further contacts in
boundary order, including faces which split a hole into several components.
The profile file gives necessary root words and inventories; all occurrences
of Z in a completion must pass that inventory's domain. Polygonal angular
completions are exported for independent geometric tests whenever present.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time

from parquet_f_cap_witnesses import oriented_faces
from parquet_small_z_3355_cap_inputs import arrangement, hinge_table, ID, WORDS_SORT
from parquet_small_z_pentagon_frontier import orientations, partial_pentagons
from parquet_small_z_short_chain import patch
from parquet_site_hull_catalogue import load_catalogue

BASE=Path(__file__).resolve().parents[1]
PROFILES=BASE/'output/parquet-site-hull-decision'
LABEL={60:3,90:4,108:5,120:6}
DEG={v:k for k,v in LABEL.items()}

def default_profile(n):
    refined=PROFILES/('p6-profile-domains21-23.json' if n<=23 else f'p6-profile-domains{n}.json')
    return refined if refined.is_file() else PROFILES/'p6-projected-all-orders.json'


def file_hash(path):
    digest=sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):digest.update(block)
    return digest.hexdigest()

def bounded_profile(rec):
    """Intersect a residual profile with the independent six-P incidence certificates."""
    if not rec.get('excluded_q932'):return rec
    n=rec['vertices']
    upper=next(row['maximum_z'] for row in json.loads((PROFILES/'p6-trapezoid-bounds.json').read_text())['all']
               if row['n']==n)
    keep={tuple(t) for root in rec['root_face_inventories'] for t in root['TRAZ']
          if upper is not None and t[-1]<=upper}
    if n==42:
        outer=json.loads((PROFILES/'p6-inventory-outer-n42.json').read_text())
        keep.intersection_update(map(tuple,outer['TRAZ']))
        for row in json.loads((PROFILES/'p6-inventory-supported-n42-z12.json').read_text()):
            if row['domains']['all']['status']=='infeasible':keep.discard(tuple(row['TRAZ']))
    roots=[root|{'TRAZ':[t for t in root['TRAZ'] if tuple(t) in keep]}
           for root in rec['root_face_inventories']]
    rec=rec|{'root_face_inventories':[root for root in roots if root['TRAZ']]}
    if 'inventory_domains' in rec:
        rec['inventory_domains']=[r for r in rec['inventory_domains'] if tuple(r['TRAZ']) in keep]
    return rec


def domains_from_record(rec,selected=None):
    belts=json.loads((BASE/'output/parquet-pass-5.json').read_text())['belts'].values()
    pentagons={row['id']:orientations(row['fans']) for row in belts
               if 'open' in row['closure_status'] and row['id']!='H381'
               and (not rec.get('excluded_q932') or row['id']!='Q932')}
    inventories={}
    for root in rec['root_face_inventories']:
        if selected is not None and all(tuple(t) not in selected for t in root['TRAZ']):continue
        ring=tuple(map(tuple,root['ring']))
        disk=patch(ring,root['word'])
        rows={arrangement(faces) for faces in (disk,[(v[::-1],w[::-1])for v,w in disk])}
        for counts in root['TRAZ']:
            if selected is not None and tuple(counts) not in selected:continue
            inventories.setdefault(tuple(counts)+(6,),set()).update(rows)
    details={tuple(row['TRAZ'])+(6,):row for row in rec.get('inventory_domains',[])}
    if selected is not None and not inventories:raise ValueError('Requested inventory absent from profile')
    if 'inventory_domains' in rec and not inventories.keys()<=details.keys():
        raise ValueError("Inventory and star domain keys disagree")
    if selected is None and 'inventory_domains' in rec and details.keys()!=inventories.keys():
        raise ValueError("A star domain has no rooted inventory")
    belt_sets={}
    for counts,zrows in sorted(inventories.items()):
        data=details.get(counts,{})
        keys=tuple(data.get('pentagon_belts',pentagons))
        if keys not in belt_sets:belt_sets[keys]=set().union(*(pentagons[k] for k in keys))
        prows=belt_sets[keys]
        yield counts,zrows,prows,data.get('vertex_star_maxima',[])


def domains_for_profile(report,n):
    rec=next(r for r in json.loads(report.read_text()) if r['vertices']==n)
    return domains_from_record(bounded_profile(rec))


def control_domains(fs):
    facets=oriented_faces([(tuple(v),tuple(LABEL[x] for x in a)) for v,a in fs])
    psets=set()
    for _, sectors in partial_pentagons(facets):
        assert all(closed for _,_,closed in sectors)
        psets.update(orientations(tuple(left for left,_,_ in sectors)))
    zsets=set()
    for i,(_,w) in enumerate(facets):
        if len(w)==4 and w[0]!=w[2]:
            zsets.update(arrangement(f,i) for f in (facets,[(v[::-1],s[::-1])for v,s in facets]))
    def kind(w):
        if len(w)==3:return 0
        if len(w)==5:return 4
        if w[0]==4:return 1
        return 2 if w[0]==w[2] else 3
    counts=Counter(kind(w) for _,w in facets)
    turns={}
    for v,w in facets:
        for i,x in enumerate(v):
            turns.setdefault(x,{})[v[i-1]]=(v[(i+1)%len(v)],w[i])
    stars=Counter()
    for around in turns.values():
        nbr=next(iter(around))
        star=[]
        for i in range(len(around)):
            nbr,a=around[nbr]
            star.append(a)
        stars[min(tuple(s[j:]+s[:j]) for s in (star,star[::-1]) for j in range(len(s)))]+=1
    return (tuple(counts[i] for i in range(5)),zsets,psets,sorted(stars.items())),facets


def write_domain(path,zrows,prows,hinges,stars):
    with path.open('w') as f:
        print(len(WORDS_SORT),file=f)
        for w in WORDS_SORT:print(len(w),*w,file=f)
        for rows in (zrows,prows):
            print(len(rows),file=f)
            for row in sorted(rows):
                print(*(x for sector in row for x in (len(sector),*sector)),file=f)
        print(len(hinges),file=f)
        for h in hinges:print(*h,file=f)
        print(len(stars),file=f)
        for angles,cap in stars:print(cap,len(angles),*angles,file=f)


def store(path,record):
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(record,indent=2)+'\n')
    tmp.replace(path)


def run_job(job,binary,build_hash,work,hinges,cap):
    name,n,model,(inventory,zrows,prows,stars)=job
    tag=name+'-'+str(n)+'-'+'-'.join(map(str,inventory))
    dom,inp,out,save=[work/(tag+s) for s in ('.domain','.in','.maps','.json')]
    write_domain(dom,zrows,prows,hinges,stars)
    with inp.open('w') as f:
        print(n,*inventory,len(model),file=f)
        for v,w in model:print(ID[w],*v,file=f)
    key=sha256(build_hash+dom.read_bytes()+inp.read_bytes()).hexdigest()
    if save.exists() and out.exists():
        cached=json.loads(save.read_text())
        if (cached['status']=='exhausted' and cached['input_sha256']==key and
                cached['maps_sha256']==file_hash(out)):
            print(json.dumps(cached),flush=True)
            return cached
    t=time.monotonic()
    proc=subprocess.run([str(binary),str(dom),str(inp),str(cap),str(out)],
                        capture_output=True,text=True,check=True)
    nodes,accepted,status=proc.stdout.split()
    accepted=int(accepted)
    if model and (status!='exhausted' or accepted!=1):
        raise ValueError(f'Control {name} gave {accepted}, {status}')
    with out.open() as stream:
        if sum(1 for _ in stream)!=accepted:raise ValueError('Map export count mismatch')
    rec=dict(scope=name,vertices=n,inventory_TR_AZP=inventory,
             oriented_z_rows=len(zrows),oriented_p_rows=len(prows),vertex_star_types=len(stars),
             nodes=int(nodes),closed_angular_maps=accepted,status=status,
             seconds=round(time.monotonic()-t,3),input_sha256=key,
             maps_file=out.name,maps_sha256=file_hash(out))
    store(save,rec)
    print(json.dumps(rec),flush=True)
    return rec


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=22)
    parser.add_argument('--profiles',type=Path)
    parser.add_argument('--control',help='replay one archived six-pentagon map (or use all)')
    parser.add_argument('--nodes',type=int,default=0,help='per-inventory cap; zero runs to exhaustion')
    parser.add_argument('--workers',type=int,default=1,help='concurrent inventories')
    parser.add_argument('--inventory',type=int,nargs=4,metavar=('T','R','A','Z'),
                        help='run only this inventory for benchmarking')
    parser.add_argument('--work',type=Path,required=True)
    args=parser.parse_args()
    if args.nodes<0 or args.workers<1:parser.error('need nonnegative node budget and positive worker count')
    if args.profiles is None and not args.control:
        args.profiles=default_profile(args.order)
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    binary=work/'fill'
    cpp=Path(__file__).with_suffix('.cpp')
    subprocess.run(['c++','-std=c++17','-O3',str(cpp),'-o',str(binary)],check=True)
    if args.control:
        catalogue=load_catalogue(6)
        controls=catalogue.items() if args.control=='all' else [(args.control,catalogue[args.control])]
    else:
        controls=[('residual',None)]
    hinges=hinge_table()
    jobs=[]
    for name,fs in controls:
        if fs:
            domain,model=control_domains(fs)
            if not domain[0][3]:continue
            n=len({v for vs,_ in model for v in vs})
            jobs.append((name,n,model,domain))
        else:
            sel={tuple(args.inventory)} if args.inventory is not None else None
            rec=next(r for r in json.loads(args.profiles.read_text()) if r['vertices']==args.order)
            jobs.extend((name,args.order,[],d) for d in domains_from_record(bounded_profile(rec),sel))
    build_hash=sha256(binary.read_bytes()).digest()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=list(pool.map(lambda job:run_job(job,binary,build_hash,work,hinges,args.nodes),jobs))
    store(work/'summary.json',dict(results=results,node_cap=args.nodes,single_inventory=args.inventory,
          vertices=None if args.control else args.order,
          profile_sha256=None if args.control else sha256(args.profiles.read_bytes()).hexdigest()))


if __name__=='__main__':main()

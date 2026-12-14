"""Run the shared-prefix census on batches with fixed order and Z count.

The projections give one set of permitted collars and angular stars for
each inventory. Their bit memberships follow each partial disk individually.
Each terminal retains precisely its own inventory; every map is exported.
"""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time
from parquet_six_pentagon_fill import domains_for_profile, file_hash, hinge_table, store, WORDS_SORT


def write(path,n,batch,hinges):
    collars=[]
    for which in (1,2):
        masks=defaultdict(int)
        for i,item in enumerate(batch):
            for row in item[which]:masks[row]|=1<<i
        collars.append(sorted(masks.items()))
    with path.open('w') as f:
        print(len(WORDS_SORT),file=f)
        for w in WORDS_SORT:print(len(w),*w,file=f)
        for rows in collars:
            print(len(rows),file=f)
            for row,_ in rows:print(*(x for s in row for x in (len(s),*s)),file=f)
        print(len(hinges),file=f)
        for h in hinges:print(*h,file=f)
        print(n,len(batch),file=f)
        for rows in collars:print(len(rows),*(m for _,m in rows),file=f)
        for counts,_,__,stars in batch:
            print(*counts,len(stars),file=f)
            for angles,lim in stars:print(lim,len(angles),*angles,file=f)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--order',type=int,required=True)
    ap.add_argument('--profiles',type=Path,required=True)
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--reference',type=Path,help='cross-check against an exhausted single-inventory output directory')
    ap.add_argument('--batch',type=int,default=64)
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--nodes',type=int,default=0,help='per-batch node limit, 0 exhausts')
    ap.add_argument('--z',type=int,help='restrict this run to exactly this many trapezoids')
    a=ap.parse_args()
    if not 1<=a.batch<=64 or a.nodes<0 or a.workers<1:ap.error('invalid batch, nodes or workers')
    a.work.mkdir(parents=True,exist_ok=True)
    binary=(a.work/'batched').resolve()
    subprocess.run(['c++','-std=c++17','-O3',str(Path(__file__).with_suffix('.cpp')),'-o',str(binary)],check=True)
    groups=defaultdict(list)
    for item in domains_for_profile(a.profiles,a.order):
        z=item[0][3]
        if a.z is None or a.z==z:groups[z].append(item)
    chunks=[(z,i//a.batch,rows[i:i+a.batch]) for z,rows in sorted(groups.items()) for i in range(0,len(rows),a.batch)]
    if not chunks and a.z is not None:raise ValueError('empty inventory selection')
    hinges=hinge_table()
    binary_hash=sha256(binary.read_bytes()).hexdigest()
    def run(job):
        z,i,sub=job
        tag=f'v{a.order}-z{z}-batch{i}'
        dom=a.work/(tag+'.domain');maps=a.work/(tag+'.maps')
        write(dom,a.order,sub,hinges)
        domain_hash=sha256(dom.read_bytes()).hexdigest()
        save=a.work/(tag+'.json')
        if save.exists() and maps.exists():
            previous=json.loads(save.read_text())
            if (previous.get('binary_sha256')==binary_hash and previous.get('domain_sha256')==domain_hash
                    and previous['status']=='exhausted' and previous['maps_sha256']==file_hash(maps)):
                print(z,i,len(sub),previous['nodes'],previous['maps'],'reused',flush=True)
                return previous
        start=time.monotonic()
        cp=subprocess.run([str(binary),str(dom),str(a.nodes),str(maps)],capture_output=True,text=True,check=True)
        nodes,accepted,status=cp.stdout.split()
        if status not in ('exhausted','limited'):raise ValueError('unexpected search result')
        with maps.open('rb') as f:
            h=sha256();count=0
            for line in f:h.update(line);count+=1
        if count!=int(accepted):raise ValueError('terminal map count mismatch')
        result=dict(z=z,batch=i,nodes=int(nodes),maps=count,status=status,
                    seconds=round(time.monotonic()-start,3),inventories=[r[0] for r in sub],
                    binary_sha256=binary_hash,domain_sha256=domain_hash,maps_file=maps.name,maps_sha256=h.hexdigest())
        store(save,result)
        print(z,i,len(sub),nodes,accepted,status,result['seconds'],flush=True)
        return result
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        results=list(pool.map(run,chunks))
    summary=dict(order=a.order,z_restriction=a.z,batch_size=a.batch,node_cap=a.nodes,
                 binary_sha256=binary_hash,profile_sha256=sha256(a.profiles.read_bytes()).hexdigest(),results=results)
    if a.reference:
        requested={tuple(counts) for record in results for counts in record['inventories']}
        old=[r for r in json.loads((a.reference/'summary.json').read_text())['results']
             if tuple(r['inventory_TR_AZP']) in requested]
        if {tuple(r['inventory_TR_AZP']) for r in old}!=requested or len(old)!=len(requested):
            raise ValueError('reference inventory lists disagree')
        def maps_by_inventory(folder,records):
            maps=Counter()
            for record in records:
                binary=(folder/record['maps_file']).read_bytes()
                if sha256(binary).hexdigest()!=record['maps_sha256'] or record['status']!='exhausted':
                    raise ValueError('reference check requires intact, exhausted branches')
                maps.update(binary.splitlines())
            return maps
        baseline=maps_by_inventory(a.reference,old)
        if baseline!=maps_by_inventory(a.work,results):raise ValueError('exported angular maps differ')
        summary['reference_check']=dict(identical_rooted_maps=sum(baseline.values()),
            individual_nodes=sum(r['nodes'] for r in old),grouped_nodes=sum(r['nodes'] for r in results))
    store(a.work/'summary.json',summary)


if __name__=='__main__':main()

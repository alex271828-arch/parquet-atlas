"""Balance facet collars for fixed vertex-star multiplicities.

Multiplicity of each marked sector at vertices is fixed. Facet collars consume
those sectors and must meet across common edges. Auxiliary half-edge-pair
counts are determined by the facet counts, so each integral solution is
enumerated once.
"""
from collections import Counter,defaultdict
from pathlib import Path
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import json
from time import monotonic
from ortools.sat.python import cp_model
from collar_inventory import role,face_type,add_grouped_edges
import collars


def initialize(angular,profiles):
    global TABLE, ROWS, STAR, INVS, COUNTS, ALLOWED, SIGS, TYPES
    TABLE=json.loads(Path(angular).read_text())
    RAW=json.loads(Path(profiles).read_text())
    ROWS=TABLE['rows'];STAR=RAW['stars'];INVS=RAW['profiles'];COUNTS=RAW['inventory']
    ALLOWED=[int(x,16).to_bytes((len(INVS)+7)//8,'little') for x in TABLE['allowed']]
    SIGS=[Counter(role(w) for w in row['fans']) for row in ROWS];TYPES=[face_type(row['fans']) for row in ROWS]

def solve(job):
    i,seconds,cap=job;start=monotonic()
    profile=INVS[i];wanted=Counter()
    for s,n in zip(STAR,profile):
        for j in range(len(s)):wanted[role(s[j:]+s[:j])]+=n
    mask=1<<(i%8)
    ids=[j for j,vec in enumerate(ALLOWED) if vec[i//8]&mask]
    model=cp_model.CpModel();byface=defaultdict(list);slots=defaultdict(list)
    xs=[]
    for j in ids:
        nmax=min(COUNTS[TYPES[j]],*(wanted[s]//b for s,b in SIGS[j].items()))
        x=model.new_int_var(0,nmax,'c');xs.append(x);byface[TYPES[j]].append(x)
        for s,b in SIGS[j].items():slots[s].append(b*x)
    for k,n in COUNTS.items():model.add(sum(byface[k])==n)
    for s in set(slots)|set(wanted):model.add(sum(slots[s])==wanted[s])
    darts=sum(len(s)*n for s,n in zip(STAR,profile))
    add_grouped_edges(model,[ROWS[j] for j in ids],xs,darts)
    solver=cp_model.CpSolver();solver.parameters.num_search_workers=1
    solver.parameters.enumerate_all_solutions=True;solver.parameters.max_time_in_seconds=seconds
    result=[]
    class Record(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            sol=[(j,self.value(x)) for j,x in zip(ids,xs) if self.value(x)]
            if len(result)>=cap:self.stop_search()
            else:result.append(sol)
    status=solver.solve(model,Record())
    return dict(profile=i,available=len(ids),exhausted=status in (cp_model.OPTIMAL,cp_model.INFEASIBLE),
                multiplicities=result,seconds=round(monotonic()-start,3))

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('profiles',type=Path);p.add_argument('angular',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--seconds',type=float,default=2);p.add_argument('--cap',type=int,default=1000)
    p.add_argument('--continue-from',type=Path)
    a=p.parse_args()
    initialize(a.angular,a.profiles)
    live=0
    for s in TABLE['allowed']:live|=int(s,16)
    indices=[i for i in range(len(INVS)) if live&(1<<i)]
    if a.continue_from:
        done={r['profile'] for r in map(json.loads,a.continue_from.read_text().splitlines()) if r['exhausted']}
        indices=[i for i in indices if i not in done]
    jobs=[(i,a.seconds,a.cap) for i in indices]
    t=monotonic();finished=0;feasible=0;num=0
    with ProcessPoolExecutor(a.workers,initializer=initialize,initargs=(a.angular,a.profiles)) as pool, a.output.open('w') as out:
        for k,r in enumerate(pool.map(solve,jobs,chunksize=1),1):
            out.write(json.dumps(r,separators=(',',':'))+'\n');out.flush()
            finished+=r['exhausted'];feasible+=bool(r['multiplicities']);num+=len(r['multiplicities'])
            if k%100==0 or k==len(jobs):print(k,len(jobs),'exhausted',finished,'witnesses',feasible,num,'seconds',round(monotonic()-t,1),flush=True)

if __name__=='__main__':main()

"""The complementary branch with no trivalent outer end of a four-link spoke."""
from collections import Counter
from multiprocessing import Pool
from flint import ctx
from parquet_c5_five_rims import *
from parquet_layer_links import angle

def tagged(rows):
    out=[]
    for station in rows:
        choices=[]
        for b,e,c,p in station:
            v=[]
            for w,k in p:
                if not any(s>=3 for s in k):
                    v.append((w,k));continue
                if sum(map(angle,w))+max(0,4-len(w))*angle(3)>=2:break
                v.append((w,k,4))
            else:choices.append((b,e,c,tuple(v)))
        out.append(choices)
    return out

def check(job):
    i,r,old=job
    with ctx.workprec(128):
        j=r.index(V);st=Belt(r[j:]+r[:j]);rows=tagged(st.stations)
        todo=[tuple(q[0]) for q in old['open_cells']]
        out=[];count=Counter()
        while todo:
            k,n=todo.pop();count['cells']+=1
            hs=st.hinges(((k,n),))
            if hs is None or not cyclic_choices(rows,((0,1),),hs,WORDS,LABELS,ADJACENT,False):continue
            if n>=1024:out.append((k,n))
            else:todo.extend(((2*k,2*n),(2*k+1,2*n)))
        return dict(number=i,ring=r,open_cells=out,stats=count)

def run(workers):
    baseline=load(OUT/'parquet-c5-five-rims-coupled-8.json.gz')
    jobs=[(i,r,row) for i,(r,row) in enumerate(zip(data(),baseline),1) if r.count(V)==1]
    with Pool(workers,maxtasksperchild=10) as pool:
        res=list(pool.imap_unordered(check,jobs,chunksize=1))
    res.sort(key=lambda row:row['number'])
    save(OUT/'parquet-c5-five-rim-no-anchors.json.gz',res)
    print(len(res),sum(bool(x['open_cells']) for x in res),sum(len(x['open_cells']) for x in res))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))

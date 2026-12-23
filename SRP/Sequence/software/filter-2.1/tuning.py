"""Measure marginal contradiction rates, never infer emptiness from a sample."""
import random
from time import perf_counter_ns
from engine import jobs, read_row, prewarm

PREFIX = ('gram','bins256')


def record_costs(task):
    import standard
    n, batch = task
    rows=[]
    for index,line in batch:
        row=read_row(line,n,'F')
        times={}
        for name,check in standard.STAGES:
            tic=perf_counter_ns()
            try:
                reject=check(row['faces'])['excluded']
            except ArithmeticError:
                reject=False
            times[name]=(perf_counter_ns()-tic,bool(reject))
            if name in PREFIX and reject:
                break
        rows.append((index,row['candidate_id'],times))
    return rows


def order(rows,names):
    # Preserve two cheap local tests. Each global test earns credit only for
    # rows not already excluded by a cheaper earlier test.
    selected=list(PREFIX)
    live=[cost for i,key,cost in rows if len(cost)>len(PREFIX)]
    while live and len(selected)<len(names):
        possible=[x for x in names if x not in selected]
        def gain(x):
            return sum(r[x][1] for r in live)/max(1,sum(r[x][0] for r in live))
        best=max(possible,key=gain)
        if not gain(best):
            break
        live=[r for r in live if not r[best][1]]
        selected.append(best)
    return selected+[x for x in names if x not in selected]


def score(rows,sequence):
    spent=0
    hits={k:0 for k in sequence}
    for _,key,times in rows:
        for test in sequence:
            cost,excluded=times[test]
            spent+=cost
            if excluded:
                hits[test]+=1
                break
    return dict(nanoseconds=spent,exclusions=hits,retained=len(rows)-sum(hits.values()))


def tune(path,source,amount,workers):
    import standard
    n=source['pass_number']
    size=min(source['records']//2,amount)
    if size<1:
        raise ValueError('Tuning requires at least two input records')
    prewarm('F')
    seed=int(source['sha256'][:16],16)
    chosen=random.Random(seed).sample(range(source['records']),2*size)
    targets=set(chosen)
    training=set(chosen[:size])
    def inputs():
        batch=[]
        with path.open('rb') as stream:
            for i,line in enumerate(stream):
                if i in targets:
                    batch.append((i,line))
                if len(batch)==8:
                    yield n,batch
                    batch=[]
        if batch:
            yield n,batch
    rows=sorted(row for block in jobs(record_costs,inputs(),min(workers,(2*size+7)//8)) for row in block)
    if {r[0] for r in rows}!=targets:
        raise ValueError('Tuning population changed')
    fit=[r for r in rows if r[0] in training]
    holdout=[r for r in rows if r[0] not in training]
    default=[k for k,_ in standard.STAGES]
    proposed=order(fit,default)
    before,after=score(holdout,default),score(holdout,proposed)
    if before['retained']!=after['retained']:
        raise ValueError('Different retention after ordering')
    chosen=proposed if after['nanoseconds']<before['nanoseconds'] else default
    return dict(input=source,seed=seed,training_count=size,validation_count=size,
                default=default,proposed=proposed,order=chosen,
                estimated_default=before,estimated_proposed=after,
                training_ids=[r[1] for r in fit],validation_ids=[r[1] for r in holdout])

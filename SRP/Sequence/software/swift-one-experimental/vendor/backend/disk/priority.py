"""A diverse, bounded first sweep before fair catalogue enumeration."""
from collections import defaultdict
from time import monotonic

import numpy as np
from flint import ctx

from catalogue import batch, chart_id, metrics, stages
from companion import compatible
from compile import Unsupported, register
from deep import pilot
from plans import signature


def _layers(faces, diameter, deadline=None):
    """Each quick layer has a work budget; the independent fair queue still visits it."""
    for j,(kind,size,_) in enumerate(stages(faces)):
        if kind=='orders' or size>diameter:break
        cursor=None
        for _ in range(256):
            if deadline is not None and monotonic()>=deadline:return
            limit,work=(16,256) if deadline is not None else (128,8192)
            plans,cursor=batch(faces,j,cursor,limit=limit,work=work)
            for plan in plans:
                if deadline is not None and monotonic()>=deadline:return
                yield plan
            if cursor is None:break


def seed(faces, lib, workers, screen):
    """Return (winning plan or None, remaining finalist plans, selection receipt).

    Pilots measure work only. Both complete circles and all sign sheets must
    be started afresh for each nominated system.
    """
    t=monotonic();pool=defaultdict(list);seen=set()
    for q in _layers(faces,23,t+8.):
        identity=chart_id(q)
        if identity in seen:continue
        seen.add(identity);m=metrics(q)
        if m['hall_rank']<2:continue
        # Whole-body candidates form a class of their own, ordered first.
        size=0 if len(q['face_ids'])==len(faces) else len(q['face_ids'])
        key=(frozenset(signature(q)),size)
        quality=(m['first_pair_lift'],m['pair_dependency_width'],-m['reached_vertices'],
                 -m['closures'],m['total_lifts'],identity)
        bucket=pool[key];bucket.append((quality,q))
        if len(bucket)>4:bucket.sort(key=lambda r:r[0]);del bucket[4:]
    keys=sorted(pool,key=lambda k:(min(x[0] for x in pool[k]),k[1],tuple(sorted(k[0]))))
    proposals=[]
    for index in range(4):
        by_size=defaultdict(list)
        for key in keys:
            bucket=sorted(pool[key],key=lambda r:r[0])
            if index<len(bucket):by_size[key[1]].append(bucket[index][1])
        for rank in range(max(map(len,by_size.values()),default=0)):
            for size in sorted(by_size):
                if rank<len(by_size[size]):proposals.append(by_size[size][rank])
    ranked=[];table=[]
    with ctx.workprec(160):
        for order,q in enumerate(proposals[:72]):
            try:p,_=register(lib,q,tracked=0)
            except Unsupported:continue
            cost=pilot(lib,p,workers,screen)
            table.append(dict(id=chart_id(q),disk_faces=len(q['face_ids']),axes=signature(q),
                              coarse_work=cost))
            ranked.append((cost,order,p,q,table[-1]))
    finalists=[]
    for _,order,p,q,row in sorted(ranked,key=lambda r:r[:2])[:8]:
        cost=pilot(lib,p,workers,screen,refine=True)
        row['refined_work']=cost
        finalists.append((cost,order,q))
    finalists.sort(key=lambda r:r[:2])
    receipt=dict(structural_candidates=len(seen),hinge_size_classes=len(keys),
                 pilot_table=table,seconds=monotonic()-t,
                 winner=chart_id(finalists[0][2]) if finalists else None)
    return (finalists[0][2] if finalists else None),[q for _,_,q in finalists[1:]],receipt


def partner(faces, base, lib, rows, depth, workers, screen, seconds=8.):
    """Nominate a companion on identical hinges. Return (plan, id, receipt)."""
    if faces!=base['whole_body_faces']:raise ValueError('Unrelated companion domain')
    axes=signature(base);base_id=chart_id(base);limit=min(24,len(rows))
    rng=np.random.default_rng(41+depth)
    test=rows[rng.choice(len(rows),limit,replace=False)]
    best=limit;winner=program=None;seen=set();n=0;t=monotonic()
    with ctx.workprec(160):
        for q in _layers(faces,27,t+seconds):
            if set(signature(q))!=set(axes):continue
            identity=chart_id(q)
            if identity in seen or identity==base_id:continue
            seen.add(identity)
            try:i,_=register(lib,q,tracked=0)
            except Unsupported:continue
            n+=1
            kept=int(compatible(lib,i,axes,signature(q),test,depth,workers,screen).sum())
            if kept<best:best=kept;winner=q;program=i
            if not kept:break
    report=dict(compiled=n,sample_depth=depth,sample_cells=limit,best_remaining=best,
                seconds=monotonic()-t,time_budget=seconds,deadline_reached=monotonic()>=t+seconds,
                minimum_exclusions=(limit+9)//10)
    if limit-best<report['minimum_exclusions']:winner=program=None
    return winner,program,report

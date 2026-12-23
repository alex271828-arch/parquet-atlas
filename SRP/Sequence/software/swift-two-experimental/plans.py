"""Start on one rigid face, pivoting two incident panels independently."""
from math import inf
from itertools import combinations

def has_two_hinges(faces):
    """Peel each vertex with at most three unmarked incident edges."""
    edges = sorted({tuple(sorted((a,b))) for f in faces for a,b in zip(f,f[1:]+f[:1])})
    n = 1+max(map(max,faces))
    stars = [0]*n
    for j,(a,b) in enumerate(edges):
        stars[a] |= 1<<j
        stars[b] |= 1<<j
    def spans(mark):
        remaining = ((1<<len(edges))-1) ^ mark
        while remaining:
            old = remaining
            for star in stars:
                if (remaining & star).bit_count() <= 3:
                    remaining &= ~star
            if remaining == old:
                return False
        return True
    marks = [1<<j for j in range(len(edges))]
    return not any(map(spans,marks)) and any(spans(i|j) for i,j in combinations(marks,2))

def direct_starts(model):
    """Enumerate actual hinges even if the shortest distance walk is shorter."""
    across = {(f[i-1],b): f for f in model.faces for i,b in enumerate(f)}
    for fi,f in enumerate(model.faces):
        s = model.close(model.masks[fi])
        tips = []
        for i,b in enumerate(f):
            a=f[i-1]
            pair=(1<<a)|(1<<b)
            candidates=[v for v in across[b,a] if not s&(1<<v) and model.adj[v]&s==pair]
            if candidates:
                v=min(candidates)
                tips.append((v,model.close(s|(1<<v))))
        for (v,left),(w,right) in combinations(tips,2):
            if left&(1<<w) or right&(1<<v):
                continue
            if model.close(left|right)==model.all:
                yield fi,(v,w)

def openings(model):
    """Return starts on the base face and the full list of circle pairs."""
    if not has_two_hinges(model.faces):
        raise ValueError("Expected minimum hinge count two")
    k, variants = model.openings(inf)
    if k != 2:
        return list(direct_starts(model)), []
    direct = {}
    for fi, seeds in variants:
        a, b = seeds
        mask = model.masks[fi]
        u, v = model.adj[a] & mask, model.adj[b] & mask
        if u.bit_count() == v.bit_count() == 2 and u != v:
            key = (fi, *sorted((u, v)))
            direct.setdefault(key,(fi,seeds))
    return list(direct.values()) or variants, variants

def conditioning(plan):
    # A sphere built over two equal sectors can have coincident anchors.
    # A known reflected partner removes that branch without a division.
    slots = [i for i,(t,_,a,b,c,r) in enumerate(plan.ops)
             if t==3 and r[-1]<0 and r[1]==r[2] and r[3]==r[4]]
    return (len(slots), plan.score[1], -sum(slots), plan.score)

def closure_rank(plan):
    """Prefer a redundant chord before many two-valued sphere lifts.

    A chord locked by a regular face with three placed vertices adds no
    independent check. Count the remaining extra chords in order.
    """
    m = plan.model
    seen = branches = 0
    checks = []
    for t,v,a,b,c,args in plan.ops:
        if t == 3:
            extra = m.adj[v] & seen & ~((1<<a)|(1<<b)|(1<<c))
            for fi in m.stars[v]:
                if (m.masks[fi]&seen).bit_count() >= 3:
                    extra &= ~m.masks[fi]
            checks.extend([branches]*extra.bit_count())
            branches += int(args[-1]<0)
        seen |= 1<<v
    return ((checks+[m.n]*3)[:3],conditioning(plan))

def choose(model):
    options, all_starts = openings(model)
    if not options:
        return []
    by_size = {}
    for fi,seeds in options:
        size = len(model.faces[fi])
        by_size.setdefault(size,[]).append(model.build(fi,seeds))
    for group in by_size.values():
        group.sort(key=lambda plan:plan.score)
    # Interleave frame sizes, so the first alternative exposes a different
    # corner even if the initial face is part of a large symmetry orbit.
    main = [by_size[n][i] for i in range(max(map(len,by_size.values())))
            for n in sorted(by_size,reverse=True) if i<len(by_size[n])]
    ranked = main[:2] + sorted(main[2:],key=conditioning)
    def layout(plan):
        u,v = (set(op[2:4]) for op in plan.ops if op[0] in (8,12))
        # Opposite edges avoid a nearly collapsed lift at their common tip.
        return (bool(u&v), plan.score[1], conditioning(plan), plan.score)
    if len(ranked)>3:
        best = min(ranked[3:],key=layout)
        ranked.remove(best)
        ranked.insert(3,best)
    # The second hinge can also be taken on a panel opened by the first.
    # Rank these by the number of intervening rigid steps, then pivot depth.
    # They use the same two-angle cover, with the second reference frame
    # transported by the prefix of the walk.
    if len(ranked) >= 4:
        mobile = []
        for fi,seeds in all_starts:
            mask = model.masks[fi]
            if (model.adj[seeds[1]] & mask).bit_count() >= 2:
                continue
            span = model.close(mask | (1 << seeds[0])).bit_count()
            mobile.append((-span,fi,seeds))
        if mobile:
            moving = [model.build(fi,s) for _,fi,s in sorted(mobile)[:24]]
            ranked.insert(4,min(moving,key=conditioning))
    if len(ranked)>6:
        best=min(ranked[6:],key=closure_rank)
        ranked.remove(best)
        ranked.insert(6,best)
    return ranked

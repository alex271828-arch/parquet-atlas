"""Suppress rectangles between two C_k banks, where k=5,8,10."""
from itertools import combinations
from parquet_pass_b_ridge_parents import face_topology,remove_bevel,canonical

def sites(code):
    a,n,o,fs,vs,v,f=face_topology(code)
    return [d for d,e in enumerate(o) if d<e and a[d]==a[e] and a[d] in (5,8,10)
            and all(sorted(a[q] for q in vs[v[j]])==[3,a[d],a[d]] for j in (d,e))]

def suppress(code):
    changed=False
    while True:
        a,n,o,fs,vs,v,f=face_topology(code)
        def first():
            for face in fs:
                if a[face[0]]!=4 or any(len(vs[v[d]])!=3 for d in face):continue
                for j in range(2):
                    x,y,z,w=face[j:]+face[:j]
                    if (a[o[y]]==a[o[w]] and a[o[y]] in (5,8,10)
                            and all(a[o[d]]==a[n[o[d]]]==6 for d in (x,z))):
                        return face,j
        hit=first()
        if not hit: return canonical(a,n,o) if changed else code
        code=remove_bevel(code,*hit)[0]
        changed=True

def restore(code,subset):
    # Preserve all original dart IDs until the last of the independent bevels.
    if not subset: return code
    a,n,o=map(list,zip(*code))
    for d in subset:
        e=o[d]
        g,h=n[o[n[d]]],n[o[n[e]]]
        assert a[g]==a[h]==3
        x,y,z,w,u,v=range(len(n),len(n)+6)
        for c,i in ((g,u),(h,v)):
            n[n.index(c)]=i
            a[c]=6
        n.extend((y,z,w,x,g,h))
        a.extend((4,4,4,4,6,6))
        o[d],o[e]=y,w
        o.extend((u,d,v,e,x,z))
    return canonical(a,n,o)

def variants(code):
    available=sites(code)
    return {restore(code,s) for k in range(len(available)+1) for s in combinations(available,k)}

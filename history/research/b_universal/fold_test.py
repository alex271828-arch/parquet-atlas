"""Exact local fold propagation using only three- and four-valent stars.

A value is the cosine of the interior dihedral multiplied by the sines
of the two incident sectors. These sines are constant along the edge,
even on a mixed word. Unknown edges are never grounds for rejection.
"""
from collections import deque
from functools import cache
from parquet_mixed_chains import REAL, trig

@cache
def c(k):
    return trig(k,True)[0]

@cache
def tri(a,b,d):
    return c(d)-c(a)*c(b)

def across(a,b,h,d,y):
    """Known pivot between a and b. Return all four scaled folds."""
    p=a*b+y
    z=1-p*p
    u=z-a*a-b*b+2*a*b*p
    v=z-d*d-h*h+2*d*h*p
    if any(REAL.cmp(g,0)<=0 for g in (z,u,v)):
        return None
    q=(a*d+b*h-p*(a*h+b*d)-(u*v).sqrt())/z
    return y,q-b*h,p-h*d,q-d*a

def valid(t):
    key=lambda d:min(d,t.twin[d])
    todo=deque()
    quads={}
    for s in t.stars:
        if len(s)==3:
            for i,d in enumerate(s):
                todo.append((key(d),tri(t.label[d],t.label[s[(i+1)%3]],t.label[s[i-1]])))
        if len(s)==4:
            for j,d in enumerate(s):
                quads.setdefault(key(d),[]).append((s,j))
    known={}
    used=set()
    while todo:
        i,val=todo.popleft()
        if i in known:
            if known[i]!=val: return False
            continue
        known[i]=val
        for s,j in quads.get(i,()):
            if s in used: continue
            used.add(s)
            f=s[j:]+s[:j]
            ans=across(*(c(t.label[d]) for d in f),val)
            if ans is None: return False
            todo.extend((key(d),p) for d,p in zip(f[1:],ans[1:]))
    return True

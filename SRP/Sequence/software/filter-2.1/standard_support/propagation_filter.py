"""Exhaustive interval trilateration, all mirror branches retained.

A completed contradiction tree excludes; a budget, stalled construction or any
surviving placement retains. No numerical failure is a rejection.
"""
from .certificates import S,chord,cosine,ceildiv,fingerprint
from .metric_filter import add,sub,mul,key
from itertools import combinations
from math import isqrt
import time

ZERO=(0,0);ONE=(S,S)
def neg(a):return -a[1],-a[0]
def scale(a,k):return (a[0]*k,a[1]*k) if k>=0 else (a[1]*k,a[0]*k)
def square(a):
    vals=(a[0]*a[0],a[1]*a[1]);return (0 if a[0]<=0<=a[1] else min(vals)//S,ceildiv(max(vals),S))
def divide(a,b):
    if b[0]<=0:raise ArithmeticError('uncertain denominator')
    vals=[(x*S,y) for x in a for y in b]
    return min(x//y for x,y in vals),max(ceildiv(x,y) for x,y in vals)
def root(a):
    if a[1]<0:raise ArithmeticError('negative radicand')
    lo=isqrt(max(0,a[0])*S);hi=isqrt(max(0,a[1])*S)
    if hi*hi<max(0,a[1])*S:hi+=1
    return lo,hi
def vadd(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def vsub(a,b):return tuple(sub(x,y) for x,y in zip(a,b))
def vmul(a,s):return tuple(mul(x,s) for x in a)
def dot(a,b):
    total=ZERO
    for x,y in zip(a,b):total=add(total,mul(x,y))
    return total
def norm(a):
    total=ZERO
    for x in a:total=add(total,square(x))
    return total
def cross(a,b):return (sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0])))
def midpoint(a):return (a[0]+a[1])/(2*S)
def disjoint(a,b):return a[1]<b[0] or b[1]<a[0]

def check(faces,seconds=None,max_nodes=None,star=False,global_affine=False,seed_mode='triangle',forced=False,embedding=False,seed_index=None,anchor_limit=None,quotient_mirror=False,_initial_positions=None,enhanced=False,_distance_cache=None):
    if quotient_mirror and star:
        raise ValueError('Mirror quotient is only valid for orientation-independent tests')
    started=time.monotonic();deadline=started+seconds if seconds is not None else float('inf')
    if max_nodes is not None and (type(max_nodes) is not int or max_nodes<0):
        raise ValueError('max_nodes must be None or a nonnegative integer')
    if anchor_limit is not None and (type(anchor_limit) is not int or anchor_limit<1):
        raise ValueError('anchor_limit must be None or a positive integer')
    resource_reasons=set()
    def finish(**result):
        reasons=resource_reasons|set(result.get('resource_reasons', ()))
        result['resource_limited']=bool(reasons)
        result['resource_reasons']=sorted(reasons)
        result['seconds'] = time.monotonic()-started
        return result
    n=max(v for f in faces for v in f)+1;D={};adj=[set() for _ in range(n)]
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            pair=key(f[i],f[j]);value=chord(len(f),j-i)
            if pair in D:
                value=max(value[0],D[pair][0]),min(value[1],D[pair][1])
                if value[0]>value[1]:return finish(excluded=True,kind='conflicting chords',seconds=time.monotonic()-started,certificate={'format':'interval-propagation-1','input_sha256':fingerprint(faces),'max_nodes':1,'star':star,'anchor_limit':anchor_limit,'quotient_mirror':quotient_mirror})
            D[pair]=value;adj[pair[0]].add(pair[1]);adj[pair[1]].add(pair[0])
    if forced:
        from .forced_distances import ForcedDistances
        if _distance_cache is not None and _distance_cache:
            D=_distance_cache[0].fresh_seed(faces,D)
        else:
            D=ForcedDistances(faces,D)
            if _distance_cache is not None:
                _distance_cache.append(D)
        for u,v in D.proposals:adj[u].add(v);adj[v].add(u)
    if _initial_positions is None:
        triangles=[f for f in faces if len(f)==3]
        if seed_mode=='triangle' and seed_index is None and not triangles:return finish(excluded=False,reason='no triangle seed',applicable=False)
        seeds=triangles if seed_mode=='triangle' and seed_index is None else faces
        seed=max(seeds,key=lambda f:((len(f) if seed_mode=='large' else 0),sum(len(adj[v]&set(f))>=3 for v in range(n) if v not in f),sum(len(adj[v]) for v in f)))
        if seed_index is not None:seed=faces[seed_index]
        c=cosine(len(seed),1);s=root(sub(ONE,square(c)))
        positions={seed[0]:(ZERO,ZERO,ZERO),seed[1]:(ONE,ZERO,ZERO),seed[2]:(add(ONE,c),s,ZERO)}
        coefficient=add(ONE,scale(c,2))
        for i in range(3,len(seed)):
            positions[seed[i]]=vadd(positions[seed[i-3]],vmul(vsub(positions[seed[i-1]],positions[seed[i-2]]),coefficient))
    else:
        # Only a caller that reconstructs and verifies a seed may use this hook.
        positions=dict(_initial_positions)
    if enhanced:
        from .sphere_constraints import equal_sphere_pairs, impossible_collision, sphere_gram_contradiction
        collision_pairs=equal_sphere_pairs(faces)
    recurrences=[]
    for face in faces:
        if len(face)<4:continue
        c=cosine(len(face),1);a=(S+2*c[0],S+2*c[1])
        for direction in (face,list(reversed(face))):
            for k in range(len(face)):
                vertices=[direction[(k+j)%len(face)] for j in range(4)]
                recurrences.append((vertices,a))
    global_engine=None
    if global_affine:
        from .affine_propagation import AffinePropagation
        global_engine=AffinePropagation(faces)
    nodes=leaves=complete=0;reasons={};stack=[(positions, frozenset())]
    def fail(reason):
        nonlocal leaves
        leaves+=1;reasons[reason]=reasons.get(reason,0)+1
    while stack:
        if max_nodes is not None and nodes>=max_nodes:
            return finish(excluded=False,reason='node_limit',nodes=nodes,leaves=leaves,
                          max_nodes=max_nodes,pending_branches=len(stack),
                          resource_limited=True,resource_reasons=['node_limit'])
        # Explicit legacy callers may still request a time bound; production
        # wrappers never do. Certificate replay also always uses seconds=None.
        if seconds is not None and time.monotonic()>=deadline:
            return finish(excluded=False,reason='time_limit',nodes=nodes,leaves=leaves,
                          pending_branches=len(stack),resource_limited=True,
                          resource_reasons=['time_limit'])
        P,checked_vertices=stack.pop();nodes+=1
        changed=True
        while changed:
            changed=False
            for (v,a) in recurrences:
                if v[3] not in P and all(u in P for u in v[:3]):
                    P[v[3]]=vadd(P[v[0]],vmul(vsub(P[v[2]],P[v[1]]),a));changed=True
        if global_engine is not None and len(P)<n:global_engine.propagate(P)
        bad=False
        # Existing boxes are immutable along a branch; only pairs involving
        # newly placed vertices need another distance check.
        for (u,v),distance in D.items():
            if u in P and v in P and not (not forced and u in checked_vertices and v in checked_vertices) and disjoint(norm(vsub(P[u],P[v])),distance):bad=True;break
        if bad:fail('distance contradiction');continue
        if enhanced:
            if impossible_collision(P,collision_pairs):fail('forced vertex collision');continue
            if sphere_gram_contradiction(P,D,adj,n):fail('sphere Gram contradiction');continue
        if embedding:
            from .intersection_filter import intersects
            if intersects(faces,P):fail('edge crosses face');continue
        if star:
            from .star_kernel_filter import impossible_kernel
            if impossible_kernel(faces,P):fail('empty star kernel');continue
        if len(P)==n:
            complete+=1
            return finish(excluded=False,reason='surviving placement',nodes=nodes,complete=complete,seconds=time.monotonic()-started)
        options=[]
        for v in range(n):
            if v in P:continue
            anchors=sorted(adj[v]&P.keys())
            if len(anchors)>=3:options.append((len(anchors),v,anchors))
        if not options:return finish(excluded=False,reason='stalled',nodes=nodes,seconds=time.monotonic()-started)
        best=None
        ordered_options=sorted(options,reverse=True)
        # Old certificates bind their node budget to the former first-eight
        # search order. Only explicit legacy replay uses that bounded order.
        if anchor_limit is not None and len(ordered_options)>anchor_limit:
            resource_reasons.add('anchor_limit')
            ordered_options=ordered_options[:anchor_limit]
        for count,v,anchors in ordered_options:
            if best is not None and count < best[0][0]:
                break  # A smaller anchor count cannot improve the lexicographic score.
            for a,b,c in combinations(anchors,3):
                U=vsub(P[b],P[a]);V=vsub(P[c],P[a]);normal=cross(U,V);det=norm(normal)
                if det[0]<=S//1000000:continue
                score=(count,det[0])
                if best is None or score>best[0]:best=(score,v,a,b,c,U,V,normal,det)
        if best is None:return finish(excluded=False,reason='uncertain anchors',nodes=nodes,seconds=time.monotonic()-started)
        _,v,a,b,c,U,V,normal,det=best
        uu=norm(U);vv=norm(V);uv=dot(U,V)
        da,db,dc=D[key(v,a)],D[key(v,b)],D[key(v,c)]
        x=divide(sub(add(da,uu),db),(2*S,2*S));y=divide(sub(add(da,vv),dc),(2*S,2*S))
        alpha=divide(sub(mul(vv,x),mul(uv,y)),det);beta=divide(sub(mul(uu,y),mul(uv,x)),det)
        foot=vadd(vmul(U,alpha),vmul(V,beta));height=sub(da,norm(foot))
        if height[1]<0:fail('negative height');continue
        offset=vmul(normal,root(divide((max(0,height[0]),height[1]),det)))
        origin=vadd(P[a],foot)
        if quotient_mirror and all(point[2] == ZERO for point in P.values()):
            # Global reflection fixes the already placed seed plane pointwise.
            # Either sign represents the same distance-feasibility question.
            child=dict(P);child[v]=vadd(origin,offset);stack.append((child, frozenset(P)))
        else:
            for sign in (-1,1):
                child=dict(P);child[v]=vadd(origin,offset if sign==1 else tuple(neg(x) for x in offset));stack.append((child, frozenset(P)))
    proof={'format':'interval-propagation-1','input_sha256':fingerprint(faces),'max_nodes':nodes+1,'star':star,'global_affine':global_affine,'seed_mode':seed_mode,'forced':forced,'embedding':embedding,'seed_index':seed_index,'anchor_limit':anchor_limit,'quotient_mirror':quotient_mirror}
    if enhanced:proof['enhanced']=True
    return finish(excluded=True,kind='exhausted interval branches',nodes=nodes,leaves=leaves,reasons=reasons,seconds=time.monotonic()-started,certificate=proof if _initial_positions is None else None)

def verify(faces,proof):
    if proof.get('input_sha256')!=fingerprint(faces):return False
    return check(faces,seconds=None,max_nodes=proof['max_nodes'],star=proof.get('star',False),global_affine=proof.get('global_affine',False),seed_mode=proof.get('seed_mode','triangle'),forced=proof.get('forced',False),embedding=proof.get('embedding',False),seed_index=proof.get('seed_index'),anchor_limit=proof.get('anchor_limit',8),quotient_mirror=proof.get('quotient_mirror',False),enhanced=proof.get('enhanced',False))['excluded']

"""Outward interval reconstruction and generic necessary metric extension."""
from itertools import combinations
from time import monotonic
from flint import arb
from . import metric

def enclosure(x):
    """Outward qqbar -> Arb conversion through FLINT, without float rounding."""
    import algebraic as a
    from flint import ctx
    b=a.ball_alloc(1)
    try:
        a.get_ball(b,x.p,ctx.prec);s=a.ball_str(b,int(ctx.prec*.30103)+8,0)
        try:return arb(a.C.string_at(s).decode())
        finally:a.free(s)
    finally:a.ball_clear(b,1)

def initial(faces,plan,seed,construction,row):
    h=construction[0];a,b=h['edge'];p={v:tuple(map(enclosure,q)) for v,q in seed.items()}
    if 'circle_witness' in h:
        witness=h['circle_witness']
        if row.get('exact_rational')=='0':return None,dict(excluded=True,reason='circle point is a distinct seed vertex')
        from .planning import distances
        req=distances(faces)
        def radius(k):
            n,d,_=req[tuple(sorted((h['vertex'],k)))][0];return metric.chord(n,d)
        u=metric.sub(seed[b],seed[a]);length=metric.norm(u)
        origin=metric.add(seed[a],metric.scale(u,(radius(a)-radius(b)+length)/(2*length)))
        if row.get('infinity'):
            point=metric.sub(metric.scale(origin,2),seed[witness])
            if any(all(x==y for x,y in zip(point,q)) for q in seed.values()):return None,dict(excluded=True,reason='infinite parameter gives coincident labels')
            p[h['vertex']]=tuple(map(enclosure,point));return p,None
        scales=tuple(next((q[i] for q in seed.values() if q[i]),metric.A(1)) for i in range(3))
        def coords(q):return tuple(enclosure(q[i]/scales[i]) for i in range(3))
        weights=tuple(enclosure(s*s) for s in scales)
        def wd(q,r):return sum(q[i]*r[i]*weights[i] for i in range(3))
        w=coords(seed[witness]);radial=sub(w,coords(origin));u=coords(u)
        tangent=tuple(x/weights[i] for i,x in enumerate(cross(u,radial)))
        d=add(tangent,mul(arb(row['t']),radial));den=wd(d,d)
        if not den>0:return None,dict(excluded=False,reason='unresolved circle denominator')
        point=sub(w,mul(2*wd(radial,d)/den,d))
        p[h['vertex']]=tuple(point[i]*enclosure(scales[i]) for i in range(3))
        return p,None
    e,q,n,origin,radius=metric.frame(faces,plan,seed)
    e,q,n,origin=(tuple(map(enclosure,v)) for v in (e,q,n,origin))
    if row.get('infinity'):co,si=arb(-1),arb(0)
    else:
        t=arb(row['t']);co=(1-t*t)/(1+t*t);si=2*t/(1+t*t)
    trans=add(mul(co,q),mul(si,n))
    if h['kind']=='circle':p[h['vertex']]=add(origin,mul(enclosure(radius),trans))
    else:
        f=faces[h['face']];i=f.index(a);ordered=f[i:]+f[:i]
        for v,(x,y) in zip(ordered,metric.panel(len(f))):p[v]=add(p[a],add(mul(enclosure(x),e),mul(enclosure(y),trans)))
    return p,None

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(t,a):return tuple(t*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def norm(a):return dot(a,a)
def spheres(a,b,c,ra=1,rb=1,rc=1):
    """All intersections of three spheres, radii SQUARED ra,rb,rc.

    Singular anchors remain unresolved. A tangent interval includes both signs;
    no division by an uncertain Gram determinant is allowed.
    """
    u=sub(b,a);v=sub(c,a);uu=norm(u);uv=dot(u,v);vv=norm(v);g=uu*vv-uv*uv
    if not g>0:return None,dict(reason='uncertain Gram',value=str(g))
    h=(ra+uu-rb)/2;k=(ra+vv-rc)/2
    foot=add(a,mul(1/g,add(mul(h*vv-k*uv,u),mul(k*uu-h*uv,v))))
    height=ra-norm(sub(foot,a))
    if height<0:return [],dict(reason='negative height',value=str(height))
    off=mul((height.max(0)/g).sqrt(),cross(u,v))
    return [sub(foot,off),add(foot,off)],dict(gram=str(g),height=str(height))

def requirements(faces):
    req={}
    for f in faces:
        n=len(f)
        for i,j in combinations(range(n),2):
            # Correct for ANY regular n-gon. No convexity of the body is used.
            r=(arb(j-i)/n).sin_pi()**2/(arb(1)/n).sin_pi()**2
            req.setdefault(frozenset((f[i],f[j])),[]).append(r)
    return req

def extend(points,req,deadline,max_nodes=1024,checkpoint=None,faces=None):
    """Branch on all sphere signs and test every available chord immediately.

    This routine reports only absence or open. Surviving placements are NOT
    called admissible; the full enumerator keeps its domain and equivalence.
    """
    def unpack(rows):return [{k:tuple(arb(x)for x in q)for k,q in p}for p in rows]
    def pack(rows):return [[[k,[str(x)for x in q]]for k,q in p.items()]for p in rows]
    stack=unpack(checkpoint['stack']) if checkpoint else [points]
    nodes=checkpoint['nodes'] if checkpoint else 0
    proof=list(checkpoint['proof']) if checkpoint else []
    remaining=list(checkpoint['remaining']) if checkpoint else []
    vertices=set().union(*req)
    exact={}
    if faces:
        from .planning import distances
        for pair,rs in distances(faces).items():
            n,k,_=rs[0];exact[frozenset(pair)]=metric.chord(n,k)
    panel_cache={}
    def complete_panel(p,fi,anchors):
        f=faces[fi];key=(len(f),tuple(f.index(v) for v in anchors))
        if key not in panel_cache:
            local=metric.panel(len(f));ia,ib,ic=key[1]
            ax,ay=local[ia];bx,by=local[ib][0]-ax,local[ib][1]-ay;cx,cy=local[ic][0]-ax,local[ic][1]-ay
            den=bx*cy-by*cx
            panel_cache[key]=[(enclosure(((x-ax)*cy-(y-ay)*cx)/den),enclosure((bx*(y-ay)-by*(x-ax))/den)) for x,y in local]
        a,b,c=(p[v] for v in anchors);out=dict(p)
        for v,(x,y) in zip(f,panel_cache[key]):
            if v not in out:out[v]=add(a,add(mul(x,sub(b,a)),mul(y,sub(c,a))))
        return out
    initial_nodes=nodes
    while stack and nodes-initial_nodes<max_nodes and monotonic()<deadline:
        p=stack.pop();nodes+=1;bad=None
        for pair,radii in req.items():
            if pair<=p.keys():
                a,b=tuple(pair);d=norm(sub(p[a],p[b]))
                for r in radii:
                    if not (d-r).contains(0):bad=dict(reason='chord',labels=[a,b],residual=str(d-r));break
            if bad:break
        if bad:proof.append(bad);continue
        if vertices<=p.keys():
            remaining.append(dict(reason='metric candidate; exact admissibility and equivalence unresolved',points=pack([p])[0]));continue
        panels=[i for i,f in enumerate(faces or []) if 3<=len(set(f)&p.keys())<len(f)]
        if panels:
            fi=min(panels,key=lambda i:(-len(set(faces[i])-p.keys()),i));anchors=[v for v in faces[fi] if v in p][:3]
            stack.append(complete_panel(p,fi,anchors));proof.append(dict(face=fi,anchors=anchors,reason='affine regular panel',children=1));continue
        choices=[]
        for v in vertices-p.keys():
            anchors=[a for a in p if frozenset((v,a)) in req]
            if len(anchors)>=3:choices.append((-len(anchors),str(v),v,anchors))
        selected=None
        for _,_,v,anchors in sorted(choices):
            for ids in combinations(anchors,3):
                radii=[req[frozenset((v,a))][0]for a in ids]
                ss,why=spheres(*(p[a] for a in ids),*radii)
                if ss:
                    witness=next((w for w in p if w not in ids and all(frozenset((w,a)) in exact and exact[frozenset((w,a))]==exact.get(frozenset((v,a))) for a in ids)),None)
                    if witness is not None:
                        a,b,c=(p[k] for k in ids);normal=cross(sub(b,a),sub(c,a));gram=norm(normal)
                        if gram>0:
                            ss=[sub(p[witness],mul(2*dot(normal,sub(p[witness],a))/gram,normal))]
                            why=dict(reason='properness and equal input radii force reflection',witness=witness,gram=str(gram))
                if ss is not None:selected=(v,ids,ss,why);break
            if selected:break
        if selected is None:
            remaining.append(dict(reason='no nonsingular finite extension',known=list(p)));continue
        v,ids,ss,why=selected
        proof.append(dict(vertex=v,anchors=list(ids),children=len(ss),**why))
        for q in ss:stack.append(p|{v:q})
    saved=dict(stack=pack(stack),nodes=nodes,proof=list(proof),remaining=list(remaining)) if stack else None
    remaining.extend(dict(reason='work allowance' if nodes-initial_nodes<max_nodes else 'node limit',known=list(p))for p in stack)
    return dict(excluded=not remaining,nodes=nodes,pending=remaining,proof=proof,checkpoint=saved)

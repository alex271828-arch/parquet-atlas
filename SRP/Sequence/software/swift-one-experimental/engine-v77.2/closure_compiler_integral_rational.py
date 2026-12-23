"""Input-derived rational/quadratic closure compiler with bounded scalar work.

Independent copy of the preserved 2.3.10 compiler. This version memoizes exact
constant-field conversion and uses the Gram scalar identity for sphere height.
The same norm/pole and singular-component obligations remain in force.
"""
from itertools import combinations
from time import monotonic
import sympy as sp
import subprocess
from sympy.polys.domains import QQ
from sympy.polys.fields import field
from one_parameter import metric
from one_parameter.tower import Tower,Singular,Limit
from one_parameter.planning import distances

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]for i in range(3))

def compile_seed(faces,plan,seed,deadline,checkpoint=None,progress=lambda *a:None,on_checkpoint=lambda d:None):
    req=distances(faces);h=plan['hinge'];a,b=h['edge']
    # A diagonal change of coordinates removes incidental square roots in the
    # seed axes; the diagonal metric is retained exactly in every constraint.
    scales=tuple(next((q[i] for q in seed.values() if q[i]),metric.A(1)) for i in range(3))
    def coords(v):return tuple(v[i]/scales[i] for i in range(3))
    weights=tuple(x*x for x in scales)
    seedc={v:coords(q) for v,q in seed.items()}
    def radius_exact(u,v):
        size,k,_=req[tuple(sorted((u,v)))][0];return metric.chord(size,k)
    witness=None
    if h['kind']=='circle':
        ra,rb=radius_exact(h['vertex'],a),radius_exact(h['vertex'],b)
        witness=next((v for v in seed if metric.norm(metric.sub(seed[v],seed[a]))==ra
                      and metric.norm(metric.sub(seed[v],seed[b]))==rb),None)
    constants={}
    def remember(x):constants[x.text()]=metric.symbolic(x)
    for q in seedc.values():
        for x in q:remember(x)
    for x in weights:remember(x)
    frame=None
    if witness is None:
        e,q,n,origin,rad=metric.frame(faces,plan,seed)
        frame=tuple(coords(v) for v in (e,q,n,origin))+(rad,)
        for v in frame[:4]:
            for x in v:remember(x)
        remember(rad)
    if h['kind']=='hinge':
        for x,y in metric.panel(len(faces[h['face']])):remember(x);remember(y)
    # Only affine panel coefficients and chord squares enter this field.
    for f in faces:
        for i in range(1,len(f)):remember(metric.chord(len(f),i))
    progress('constants',len(constants))
    generators=list(dict.fromkeys(x for x in constants.values() if not x.is_Rational))
    K=QQ.algebraic_field(*generators) if generators else QQ
    progress('field',str(K))
    try:
        from one_parameter.fast_field import field as native_field
        F,t=native_field(K);progress('arithmetic','FLINT')
    except (OSError,ImportError,subprocess.SubprocessError):
        F,t=field('t',K);progress('arithmetic','reference')
    T=Tower(F,t,deadline)
    scalar_cache={}
    def scalar(a):
        key=a.text()
        T.check()
        if key not in scalar_cache:
            if key not in constants:constants[key]=metric.symbolic(a)
            scalar_cache[key]=T.element(F(K.from_sympy(constants[key])))
        return scalar_cache[key]
    symbolic_scalar_cache={}
    def symbolic_scalar(expression):
        T.check()
        if expression not in symbolic_scalar_cache:
            symbolic_scalar_cache[expression]=T.element(F(K.from_sympy(expression)))
        return symbolic_scalar_cache[expression]
    scalar.from_sympy=symbolic_scalar
    def vec(a):return tuple(scalar(x) for x in a)
    weights=vec(weights)
    def dot(a,b):return sum(a[i]*b[i]*weights[i] for i in range(3))
    def cross(a,b):return tuple((a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3])/weights[i] for i in range(3))
    p={v:vec(point) for v,point in seedc.items()}
    one=T.element(1);tt=T.element(t)
    if witness is not None:
        u=sub(p[b],p[a]);length2=dot(u,u)
        origin=add(p[a],scale(u,(scalar(ra-rb)+length2)/(2*length2)))
        radial=sub(p[witness],origin);tangent=cross(u,radial)
        d=add(tangent,scale(radial,tt))
        p[h['vertex']]=sub(p[witness],scale(d,2*dot(radial,d)/dot(d,d)))
        h=dict(h,circle_witness=witness)
    else:
        e,q,n,origin=map(vec,frame[:4]);rad=scalar(frame[4])
        co=(one-tt*tt)/(one+tt*tt);si=2*tt/(one+tt*tt)
        trans=add(scale(q,co),scale(n,si))
        if h['kind']=='circle':p[h['vertex']]=add(origin,scale(trans,rad))
        else:
            f=faces[h['face']];i=f.index(a);ordered=f[i:]+f[:i]
            for v,(x,y) in zip(ordered,metric.panel(len(f))):p[v]=add(p[a],add(scale(e,scalar(x)),scale(trans,scalar(y))))
    construction=[dict(h)];closures=[];tested=set()
    def implied(pairs):
        for pair in pairs:
            pair=tuple(sorted(pair));rs=req.get(pair,[])
            if rs and all(metric.chord(n,k)==metric.chord(rs[0][0],rs[0][1]) for n,k,_ in rs):tested.add(pair)
    implied(combinations(seed,2))
    if h['kind']=='circle':implied(( (h['vertex'],a),(h['vertex'],b) ))
    else:implied(combinations(faces[h['face']],2))
    def radius(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    def check_closures(stage):
        for (u,v),rs in req.items():
            if (u,v)in tested or u not in p or v not in p:continue
            tested.add((u,v))
            for size,k,fi in rs:
                z=dot(sub(p[u],p[v]),sub(p[u],p[v]))-scalar(metric.chord(size,k))
                if not z:continue
                # The algebraic norm is a necessary condition on every sign.
                # A zero norm leaves a component unresolved; try other closures.
                value=T.norm(z)
                closures.append(dict(pair=[u,v],face=fi,stage=stage,norm=value,
                                     height_count=len(T.relations),identically_zero=not bool(value)))
                if value and value.numer.degree()>=0:return True
        return False
    def check_local_closures(stage):
        from closure_local_integral_rational import candidates,equation
        radii,rows,positions=candidates(faces,p,req,scalar,dot)
        for row in rows[:4]:
            T.check();progress('local-closure',stage,{k:v for k,v in row.items() if not k.startswith('_')})
            z=equation(row,radii,positions,req,scalar,dot,cross,weights[0]*weights[1]*weights[2],T)
            if z is None or not z:continue
            value=T.norm(z)
            closures.append(dict(pair=row['vertices'],face=row['derived'][0]['face'] if row['derived'] else -1,
                stage=stage,norm=value,norm_field=row.get('projection_field',str(K)),coefficient_norm_already_applied=row.get('projection_field')=='QQ',height_count=len(T.relations),identically_zero=not bool(value),local_elimination={k:v for k,v in row.items() if not k.startswith('_')}))
            if value:return True
        return False
    from field_binding import encode,decode
    cursor=0
    if checkpoint:p,construction,closures,tested,cursor=decode(checkpoint,T,K)
    else:on_checkpoint(encode(T,K,p,construction,closures,tested,0))
    def completed(stage):
        # Commit the expensive completed closure before downstream elimination.
        on_checkpoint(encode(T,K,p,construction,closures,tested,stage))
        return T,K,p,construction,closures
    if any(c['norm'] for c in closures):return T,K,p,construction,closures
    if check_closures(cursor) or check_local_closures(cursor):return completed(cursor)
    for stage,step in enumerate(plan['steps'],1):
        if stage<=cursor:continue
        T.check();progress('step',stage,step)
        if step['kind']=='panel':
            f=faces[step['face']];local=dict(zip(f,metric.panel(len(f))));a,b,c=step['anchors']
            ax,ay=local[a];bx,by=local[b][0]-ax,local[b][1]-ay;cx,cy=local[c][0]-ax,local[c][1]-ay
            den=bx*cy-by*cx
            for v,(x,y)in local.items():
                if v not in p:p[v]=add(p[a],add(scale(sub(p[b],p[a]),scalar(( (x-ax)*cy-(y-ay)*cx)/den)),scale(sub(p[c],p[a]),scalar((bx*(y-ay)-by*(x-ax))/den))))
            implied(combinations(f,2));construction.append(step)
        else:
            v=step['vertex'];chosen=None
            for ids in combinations(step['anchors'],3):
                a,b,c=ids;u=sub(p[b],p[a]);w=sub(p[c],p[a]);N=cross(u,w);G=dot(N,N)
                if G:chosen=(ids,u,w,N,G);break
            if chosen is None:raise Singular('identically singular sphere centers')
            (a,b,c),u,w,N,G=chosen;implied(((v,a),(v,b),(v,c)));ra,rb,rc=(radius(v,j)for j in (a,b,c))
            # If a known distinct vertex is one sphere root, properness leaves
            # only its reflection. This rule is derived from distances, not IDs.
            def prescribed(k,j):
                pair=tuple(sorted((k,j)))
                if pair in req:return radius_exact(k,j)
                if k in seed and j in seed:return metric.norm(metric.sub(seed[k],seed[j]))
                return None
            witness=next((k for k in p if k != v and k not in(a,b,c) and all(
                prescribed(k,j) is not None and prescribed(k,j)==radius_exact(v,j) for j in (a,b,c))),None)
            if witness is not None:
                p[v]=sub(p[witness],scale(N,2*dot(N,sub(p[witness],p[a]))/G))
                construction.append(dict(step,anchors=[a,b,c],reflection=witness))
            else:
                uu,uw,ww=dot(u,u),dot(u,w),dot(w,w);gram=uu*ww-uw*uw;ub=(ra-rb+uu)/2;wc=(ra-rc+ww)/2
                foot=add(p[a],scale(add(scale(u,ww*ub-uw*wc),scale(w,uu*wc-uw*ub)),one/gram))
                # If F=(ww*ub-uw*wc)u+(uu*wc-uw*ub)w, then
                # F.F=gram*(ww*ub^2-2*uw*ub*wc+uu*wc^2).
                # Avoid expanding three rational coordinate squares. Separate
                # divisions retain the original gram and G pole obligations.
                form=ww*ub*ub-2*uw*ub*wc+uu*wc*wc
                rad=(ra*gram-form)/gram/G
                root=T.root(rad);p[v]=add(foot,scale(N,root));construction.append(dict(step,anchors=[a,b,c],height=len(T.relations)-1))
        on_checkpoint(encode(T,K,p,construction,closures,tested,stage))
        if check_closures(stage) or check_local_closures(stage):return completed(stage)
    return T,K,p,construction,closures

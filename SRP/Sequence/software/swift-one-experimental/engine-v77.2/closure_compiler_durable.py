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


def _fourth_chord(centers, radii, distance):
    """Gram determinant of four vectors based at the as-yet unplaced label.

    This necessary equality has no height or variable denominator. Expand by
    two rows, keeping the small original chord expressions throughout.
    """
    g = [[None]*4 for _ in range(4)]
    for i in range(4):
        g[i][i] = radii[i]
        for j in range(i):
            g[i][j] = g[j][i] = (radii[i]+radii[j]-distance(centers[i],centers[j]))/2
    # When two pairs have constant cross dot product, both pair sums are
    # perpendicular to the two independent pair differences. Their 2x2
    # Gram determinant suffices. This cancels the two coincidence factors
    # before multiplication, relying only on injectivity.
    for j in (1,2,3):
        k,l = sorted({1,2,3}-{0,j})
        m = g[0][k]
        if not any((radii[0]-radii[j], radii[k]-radii[l],
                    m-g[0][l],m-g[j][k],m-g[j][l])):
            return (radii[0]+g[0][j])*(radii[k]+g[k][l])-4*m*m
    value = 0
    for i,j in combinations(range(4),2):
        k,l = sorted({0,1,2,3}-{i,j})
        term = ((g[0][i]*g[1][j]-g[0][j]*g[1][i])
                * (g[2][k]*g[3][l]-g[2][l]*g[3][k]))
        value = value + term if (i+j)%2 else value - term
    return value


def compile_seed(faces,plan,seed,deadline,checkpoint=None,progress=lambda *a:None,on_checkpoint=lambda d:None,projection_store=None,*,event_mode=False):
    if event_mode and (checkpoint is not None or projection_store is not None):
        raise ValueError('Event masks are not represented in release checkpoints')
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
    if event_mode:
        from event_tower import EventTower
        T=EventTower(F,t,K,deadline)
    else:
        T=Tower(F,t,deadline)
    from durable_projection import digest,public,project as resume_projection
    projection_session=None
    skip_local_rows=set()
    if projection_store is not None:
        import hashlib
        from pathlib import Path
        import closure_local_durable,closure_local_next,gram_skeleton,integral_tower,integral_tower_factored,rational_projection,rational_projection_matrix,coefficient_subfield,durable_projection,field_representations,denominator_basis,field_binding
        components=[closure_local_durable,closure_local_next,gram_skeleton,integral_tower,integral_tower_factored,rational_projection,rational_projection_matrix,coefficient_subfield,durable_projection,field_representations,denominator_basis,field_binding]
        sources={Path(m.__file__).name:hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()for m in components}
        sources[Path(__file__).name]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        projection_session=projection_store.session(dict(faces=faces,plan=plan,
            seed=[[v,[x.text()for x in q]]for v,q in sorted(seed.items())],
            coefficient_modulus=None if K.is_QQ else list(map(str,K.mod.to_list())),
            coefficient_field=field_binding.descriptor(K),compiler_sources=sources))
    elif checkpoint and checkpoint.get('local_projection'):
        raise ValueError('A saved local projection requires its source-bound projection store')
    def append_local(row,z,stage):
        if z is None or not z:return False
        if row.get('projection_field')=='QQ':
            # Completed rational projections are native fractions, not Tower
            # intermediates. Check the marker without computing another norm.
            if not hasattr(z,'numer') or not hasattr(z,'denom'):
                raise ValueError('Rational projection marker requires a native fraction')
            value=T.F(z)
            for polynomial in (value.numer,value.denom):
                if not K.is_QQ and any(len(c.to_list())>1 for _,c in polynomial.items()):
                    raise ValueError('Rational projection marker has nonrational coefficients')
        else:value=T.norm(z)
        closures.append(dict(pair=row['vertices'],face=row['derived'][0]['face']if row['derived']else -1,
            stage=stage,norm=value,norm_field=row.get('projection_field',str(K)),
            coefficient_norm_already_applied=row.get('projection_field')=='QQ',height_count=len(T.relations),
            identically_zero=not bool(value),local_elimination=public(row)))
        return bool(value)
    from field_binding import encode,decode
    if checkpoint:
        # Restore before rebuilding seed coordinates and the circle that decode
        # would overwrite. Original field construction and codec are unchanged.
        p,construction,closures,tested,cursor=decode(checkpoint,T,K)
        if any(c['norm'] for c in closures):
            if checkpoint.get('local_projection'):
                raise ValueError('Completed closure cannot retain a pending projection reference')
            return T,K,p,construction,closures
        if checkpoint.get('local_projection'):
            payload=projection_session.load(checkpoint)
            progress('local-projection-resume',cursor,payload['initial_row'])
            z,row=resume_projection(payload,T,lambda phase,**metadata:progress('local-projection',cursor,phase,metadata))
            if append_local(row,z,cursor):
                on_checkpoint(encode(T,K,p,construction,closures,tested,cursor))
                return T,K,p,construction,closures
            # A zero necessary equation proves nothing. Preserve every added
            # pole and avoid repeating just that row during ordinary continuation.
            skip_local_rows.add((cursor,digest(payload['initial_row'])))
            checkpoint=encode(T,K,p,construction,closures,tested,cursor)
        # The ordinary initialization below originally started with an empty
        # tower. Reset it, then restore the unchanged or pole-extended checkpoint
        # at its original decode point before finite-tail continuation.
        T=Tower(F,t,deadline)
    from field_representations import checked,convert
    representations,representation_report=checked(K,generators)
    progress('field-representations',representation_report)
    scalar_cache={}
    def scalar(a):
        key=a.text()
        T.check()
        if key not in scalar_cache:
            if key not in constants:constants[key]=metric.symbolic(a)
            scalar_cache[key]=T.element(F(convert(K,constants[key],representations)))
        return scalar_cache[key]
    symbolic_scalar_cache={}
    def symbolic_scalar(expression):
        T.check()
        if expression not in symbolic_scalar_cache:
            symbolic_scalar_cache[expression]=T.element(F(convert(K,expression,representations)))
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
                if event_mode:
                    # Keep correlations between residuals on different sheets.
                    T.require_zero(z)
                    closures.append(dict(pair=[u,v],face=fi,stage=stage,
                        height_count=len(T.relations),surviving_words=T.count))
                    if not T.alive:return True
                    continue
                # The algebraic norm is a necessary condition on every sign.
                # A zero norm leaves a component unresolved; try other closures.
                value=T.norm(z)
                closures.append(dict(pair=[u,v],face=fi,stage=stage,norm=value,
                                     height_count=len(T.relations),identically_zero=not bool(value)))
                if value and value.numer.degree()>=0:return True
        return False
    def check_local_closures(stage):
        # Projecting a separate fragment would lose the shared sign choices.
        if event_mode:return False
        from closure_local_durable import candidates,equation
        radii,rows,positions=candidates(faces,p,req,scalar,dot)
        for row in rows[:4]:
            if (stage,digest(public(row)))in skip_local_rows:continue
            T.check();progress('local-closure',stage,{k:v for k,v in row.items() if not k.startswith('_')})
            def norm_ready(payload):
                cp=encode(T,K,p,construction,closures,tested,stage)
                projection_session.commit(payload,cp,on_checkpoint)
                progress('local-norm-checkpoint',stage,public(row))
            z=equation(row,radii,positions,req,scalar,dot,cross,weights[0]*weights[1]*weights[2],T,
                on_norm=norm_ready if projection_session is not None else None)
            if append_local(row,z,stage):return True
        return False
    from field_binding import encode,decode
    cursor=0
    if checkpoint:p,construction,closures,tested,cursor=decode(checkpoint,T,K)
    elif not event_mode:on_checkpoint(encode(T,K,p,construction,closures,tested,0))
    def completed(stage):
        # Commit the expensive completed closure before downstream elimination.
        if not event_mode:on_checkpoint(encode(T,K,p,construction,closures,tested,stage))
        return T,K,p,construction,closures
    if any(c['norm'] for c in closures):
        if checkpoint and checkpoint.get('local_projection'):
            raise ValueError('Completed closure cannot retain a pending projection reference')
        return T,K,p,construction,closures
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
            if chosen is None:
                if event_mode and step.get('noncollinearity') and len(step['anchors'])==3:
                    T.require_nonzero(T.element(0))
                    return completed(stage)
                raise Singular('identically singular sphere centers')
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
                if event_mode:
                    def distance(i,j):
                        fixed=prescribed(i,j)
                        if fixed is not None:return scalar(fixed)
                        d=sub(p[i],p[j])
                        return dot(d,d)
                    for k in sorted(p.keys()-{a,b,c}):
                        if tuple(sorted((v,k))) not in req:continue
                        equation=_fourth_chord((a,b,c,k),(ra,rb,rc,radius(v,k)),distance)
                        if not equation:continue
                        T.require_zero(equation)
                        closures.append(dict(pair=[v,k],stage=stage,kind='fourth_chord',
                            height_count=len(T.relations),surviving_words=T.count))
                        if not T.alive:return completed(stage)
                uu,uw,ww=dot(u,u),dot(u,w),dot(w,w);gram=uu*ww-uw*uw;ub=(ra-rb+uu)/2;wc=(ra-rc+ww)/2
                foot=add(p[a],scale(add(scale(u,ww*ub-uw*wc),scale(w,uu*wc-uw*ub)),one/gram))
                # If F=(ww*ub-uw*wc)u+(uu*wc-uw*ub)w, then
                # F.F=gram*(ww*ub^2-2*uw*ub*wc+uu*wc^2).
                # Avoid expanding three rational coordinate squares. Separate
                # divisions retain the original gram and G pole obligations.
                form=ww*ub*ub-2*uw*ub*wc+uu*wc*wc
                rad=(ra*gram-form)/gram/G
                if event_mode and not T.alive:return completed(stage)
                root=T.root(rad);p[v]=add(foot,scale(N,root));construction.append(dict(step,anchors=[a,b,c],height=len(T.relations)-1))
        if event_mode:
            if not T.alive:return completed(stage)
        else:on_checkpoint(encode(T,K,p,construction,closures,tested,stage))
        if check_closures(stage) or check_local_closures(stage):return completed(stage)
    return T,K,p,construction,closures

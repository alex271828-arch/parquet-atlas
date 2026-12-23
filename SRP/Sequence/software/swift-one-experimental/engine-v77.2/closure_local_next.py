"""Input-derived elimination of one or two sphere placements.

No new quadratic generator or Gram division is required. A zero Gram is retained
as an exceptional factor. Derived distances follow affine identities of a
regular input face and are necessary only on the original face constraints.
"""
from itertools import combinations
from one_parameter import metric
import gram_skeleton

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)

class LazyRadii(dict):
    """Keep derived distance expressions unevaluated until a row uses them."""
    def __getitem__(self,key):
        value=super().__getitem__(key)
        if callable(value):
            value=value();super().__setitem__(key,value)
        return value
    def copy(self):return LazyRadii(super().items())

class KnownMetric:
    """Known-center distances on the original input constraint locus.

    A prescribed chord substitutes its exact value, with source provenance.
    Otherwise the actual symbolic squared norm is computed once. These are
    necessary-locus simplifications, not unconditional identities off input.
    """
    def __init__(self,points,req,scalar,dot):
        self.points=points;self.req={frozenset(k):v for k,v in req.items()}
        self.scalar=scalar;self.dot=dot;self.cache={};self.provenance={}
    def squared(self,a,b):
        if a==b:return self.scalar(metric.A(0))
        key=frozenset((a,b))
        if key not in self.cache:
            if key in self.req:
                n,k,fi=self.req[key][0]
                self.cache[key]=self.scalar(metric.chord(n,k))
                self.provenance[key]=dict(kind='input_chord',face=fi,vertices=sorted((a,b),key=str))
            else:
                pivots=[o for o in self.points if o not in(a,b) and frozenset((o,a))in self.req and frozenset((o,b))in self.req]
                if pivots:
                    # Polarize about a center with two prescribed radii. This
                    # avoids squaring a freshly introduced quadratic lift.
                    o=min(pivots,key=str)
                    self.cache[key]=self.squared(o,a)+self.squared(o,b)-2*self.dot(sub(self.points[a],self.points[o]),sub(self.points[b],self.points[o]))
                    self.provenance[key]=dict(kind='prescribed_radius_polarization',vertices=sorted((a,b),key=str),pivot=o)
                else:
                    d=sub(self.points[a],self.points[b]);self.cache[key]=self.dot(d,d)
                    self.provenance[key]=dict(kind='symbolic_distance',vertices=sorted((a,b),key=str))
        return self.cache[key]
    def polarized(self,origin,a,b):
        return (self.squared(origin,a)+self.squared(origin,b)-self.squared(a,b))/2

def derive(faces,p,req,scalar,dot,known_metric=None):
    known_metric=known_metric or KnownMetric(p,req,scalar,dot)
    vertices=set().union(*map(set,faces));out={v:LazyRadii() for v in vertices-p.keys()};why={}
    def length(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    for v in out:
        for a in p:
            if tuple(sorted((a,v))) in req:out[v][a]=length(v,a)
    for fi,f in enumerate(faces):
        known=[a for a in f if a in p];unknown=[a for a in f if a not in p]
        if len(known)<2 or len(unknown)<2:continue
        local=dict(zip(f,metric.panel(len(f))))
        # Two fixed corners and the target determine every other face corner.
        a,b=known[:2];ax,ay=local[a];bx,by=local[b][0]-ax,local[b][1]-ay
        for v in unknown:
            vx,vy=local[v][0]-ax,local[v][1]-ay;den=vx*by-vy*bx
            for y in unknown:
                if y==v:continue
                yx,yy=local[y][0]-ax,local[y][1]-ay
                alpha=(yx*by-yy*bx)/den;gamma=(vx*yy-vy*yx)/den
                if not alpha:continue
                for c in p:
                    if c in out[v] or tuple(sorted((y,c))) not in req:continue
                    # Retain the exact affine rule, but build its expression
                    # only if a selected local closure actually uses this radius.
                    def transferred(v=v,a=a,b=b,c=c,y=y,alpha=alpha,gamma=gamma):
                        cc=known_metric.squared(a,c)
                        return length(v,a)+cc-(cc+length(y,a)-length(y,c)-2*scalar(gamma)*known_metric.polarized(a,c,b))/scalar(alpha)
                    out[v][c]=transferred
                    why[(v,c)]=dict(face=fi,target=v,through=y,anchors=[a,b],external=c)
    return out,why

def candidates(faces,p,req,scalar,dot):
    augmented=dict(p);known_metric=KnownMetric(augmented,req,scalar,dot)
    radii,why=derive(faces,p,req,scalar,dot,known_metric);rows=[]
    for v,rs in radii.items():
        if len(rs)>=4:rows.append(dict(kind='one',vertices=[v],anchors=sorted(rs),derived=[why[(v,a)] for a in rs if (v,a)in why]))
    def length(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    for v,w in combinations(sorted(radii),2):
        if tuple(sorted((v,w))) not in req:continue
        if any(v in f and w in f and len(set(f)&p.keys())>=2 for f in faces):continue
        shared=set(radii[v])&set(radii[w])
        if not shared:continue
        origin=min(shared)
        vr,wr=radii[v].copy(),radii[w].copy();virtuals=[]
        # A face corner Y=alpha*q+W supplies a dot product of r with
        # the known vector W once |q-r| and |Y-r| are prescribed.
        for q,r,qr,rr in ((v,w,vr,wr),(w,v,wr,vr)):
            if len(qr)<3 or len(rr)>=3:continue
            for fi,f in enumerate(faces):
                fixed=[a for a in f if a in p and a in qr]
                if q not in f or len(fixed)<2:continue
                a,b=fixed[:2];local=dict(zip(f,metric.panel(len(f))))
                ax,ay=local[a];bx,by=local[b][0]-ax,local[b][1]-ay;qx,qy=local[q][0]-ax,local[q][1]-ay;den=qx*by-qy*bx
                for y in f:
                    if y==q or y==r or y in p or tuple(sorted((r,y))) not in req:continue
                    yx,yy=local[y][0]-ax,local[y][1]-ay
                    alpha=(yx*by-yy*bx)/den;gamma=(qx*yy-qy*yx)/den;beta=metric.A(1)-alpha-gamma
                    if not alpha:continue
                    A=sub(p[a],p[origin]);B=sub(p[b],p[origin]);W=add(scale(A,scalar(beta)),scale(B,scalar(gamma)))
                    qa=(qr[origin]+known_metric.squared(origin,a)-qr[a])/2;qb=(qr[origin]+known_metric.squared(origin,b)-qr[b])/2
                    qW=scalar(beta)*qa+scalar(gamma)*qb
                    WW=scalar(beta*beta)*known_metric.squared(origin,a)+2*scalar(beta*gamma)*known_metric.polarized(origin,a,b)+scalar(gamma*gamma)*known_metric.squared(origin,b)
                    YY=scalar(alpha*alpha)*qr[origin]+2*scalar(alpha)*qW+WW
                    qr_dot=(qr[origin]+rr[origin]-length(q,r))/2
                    rW=(rr[origin]+YY-length(r,y))/2-scalar(alpha)*qr_dot
                    label='virtual:%s:%s:%s:%s'%(fi,q,r,y)
                    augmented[label]=add(p[origin],W);known_metric.cache[frozenset((origin,label))]=WW;rr[label]=rr[origin]+WW-2*rW
                    virtuals.append(dict(face=fi,q=q,r=r,through=y,anchors=[a,b],origin=origin,label=label))
                    break
                if len(rr)>=3:break
        if len(vr)<3 or len(wr)<3:continue
        row=dict(kind='pair',vertices=[v,w],anchors=[sorted(vr,key=str),sorted(wr,key=str)],origin=origin,
            derived=[why[(k,a)] for k in (v,w) for a in radii[k] if (k,a)in why],virtual=virtuals)
        # Pair-local virtual radii must not leak to a different pair's inference.
        row['_radii']={v:vr,w:wr};rows.append(row)
    # Four-anchor closure is cheapest; a direct/direct pair precedes inferred ones.
    rows.sort(key=lambda x:(x['kind']!='one',len(x['derived']),x['vertices']))
    for row in rows:row['_known_metric']=known_metric
    return radii,rows,augmented

def equation(row,radii,p,req,scalar,dot,cross,detmetric,T):
    """The original local norm expressed entirely in scalar Gram products.

    detmetric factors cancel by the Gram determinant identities. No new
    divisions or selected quadratic signs enter this expression.
    """
    radii=row.get('_radii',radii)
    known=row.get('_known_metric') or KnownMetric(p,req,scalar,dot)
    def length(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    origin=row['anchors'][0] if row['kind']=='one' else row['origin']
    products={}
    def elementary(a,b):
        key=frozenset((a,b))
        if key not in products:products[key]=known.polarized(origin,a,b)
        return products[key]
    def inner(a,b):return sum(x*y*elementary(i,j)for i,x in a.items()for j,y in b.items())
    def basis(a):return {a:1}
    def determinant(m):
        return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])
    def gram_cross(a,b):return determinant([[inner(u,v)for v in b]for u in a])
    def sphere(v,others):
        a,b=others[:2];u,w=basis(a),basis(b);pattern=[];values={}
        def operand(x,y,getter,role):
            key=frozenset((x,y))
            if key in known.req:
                n,k,_=known.req[key][0];pattern.append(('constant',metric.symbolic(metric.chord(n,k))))
            else:
                identity=(role,tuple(sorted((x,y),key=lambda q:(type(q).__name__,str(q)))))
                pattern.append(('unknown',identity));values[identity]=getter
        for x,y in ((origin,a),(origin,b),(a,b)):
            operand(x,y,lambda x=x,y=y:known.squared(x,y),'center')
        for target in (origin,a,b):
            operand(v,target,lambda target=target:radii[v][target],'radius')
        skeleton=gram_skeleton.compile_sphere(pattern)
        converter=getattr(scalar,'from_sympy',None)
        if converter is None:
            if hasattr(T,'F'):raise ValueError('Tower compiler must expose exact symbolic coefficient conversion')
            converter=lambda expression:expression
        evaluated=skeleton.evaluate(values,converter)
        row.setdefault('gram_skeletons',[]).append(dict(vertex=v,**skeleton.encode()))
        F={a:evaluated['fu'],b:evaluated['fv']}
        return F,u,w,evaluated['G'],evaluated['H'],evaluated['ra']
    if row['kind']=='one':
        v=row['vertices'][0];o,a,b,c=row['anchors'][:4]
        F,u,w,G,h,ra=sphere(v,[a,b]);C=basis(c)
        A=inner(F,C)-(ra+known.squared(o,c)-radii[v][c])*G/2
        b2=gram_cross([u,w,C],[u,w,C]);value=A*A-h*b2;grams=[G]
    else:
        v,w=row['vertices'];o=origin
        F,u,z,G,h,ra=sphere(v,[a for a in row['anchors'][0]if a!=o])
        J,r,s,L,k,rb=sphere(w,[a for a in row['anchors'][1]if a!=o])
        A=inner(F,J)-(ra+rb-length(v,w))*G*L/2
        B2=gram_cross([u,z,J],[u,z,J]);C2=gram_cross([r,s,F],[r,s,F])
        BC=gram_cross([u,z,J],[r,s,F])
        D=inner(u,r)*inner(z,s)-inner(u,s)*inner(z,r)
        U=A*A+B2*h-k*C2-k*D*D*h
        value=U*U-4*h*(A*A*B2-2*A*k*BC*D+k*k*C2*D*D);grams=[G,L]
    for G in grams:
        g=T.norm(G)
        if not g:return None
        T.pole(g)
    row['equation_form']='scalar_gram_norm'
    row['known_metric_dependencies']=list(known.provenance.values())
    return value

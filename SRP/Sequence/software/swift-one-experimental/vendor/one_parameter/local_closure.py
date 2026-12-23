"""Input-derived elimination of one or two sphere placements.

No new quadratic generator or Gram division is required. A zero Gram is retained
as an exceptional factor. Derived distances follow affine identities of a
regular input face and are necessary only on the original face constraints.
"""
from itertools import combinations
from . import metric

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)

def derive(faces,p,req,scalar,dot):
    vertices=set().union(*map(set,faces));out={v:{} for v in vertices-p.keys()};why={}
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
                    C=sub(p[c],p[a]);B=sub(p[b],p[a]);cc=dot(C,C)
                    # 2 C.v = (C.C + |Y-A|² - |Y-C|² - 2 gamma C.B)/alpha.
                    out[v][c]=length(v,a)+cc-(cc+length(y,a)-length(y,c)-2*scalar(gamma)*dot(C,B))/scalar(alpha)
                    why[(v,c)]=dict(face=fi,target=v,through=y,anchors=[a,b],external=c)
    return out,why

def candidates(faces,p,req,scalar,dot):
    radii,why=derive(faces,p,req,scalar,dot);rows=[]
    for v,rs in radii.items():
        if len(rs)>=4:rows.append(dict(kind='one',vertices=[v],anchors=sorted(rs),derived=[why[(v,a)] for a in rs if (v,a)in why]))
    augmented=dict(p)
    def length(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    for v,w in combinations(sorted(radii),2):
        if tuple(sorted((v,w))) not in req:continue
        if any(v in f and w in f and len(set(f)&p.keys())>=2 for f in faces):continue
        shared=set(radii[v])&set(radii[w])
        if not shared:continue
        origin=min(shared)
        vr,wr=dict(radii[v]),dict(radii[w]);virtuals=[]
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
                    qa=(qr[origin]+dot(A,A)-qr[a])/2;qb=(qr[origin]+dot(B,B)-qr[b])/2
                    qW=scalar(beta)*qa+scalar(gamma)*qb;WW=dot(W,W)
                    YY=scalar(alpha*alpha)*qr[origin]+2*scalar(alpha)*qW+WW
                    qr_dot=(qr[origin]+rr[origin]-length(q,r))/2
                    rW=(rr[origin]+YY-length(r,y))/2-scalar(alpha)*qr_dot
                    label='virtual:%s:%s:%s:%s'%(fi,q,r,y)
                    augmented[label]=add(p[origin],W);rr[label]=rr[origin]+WW-2*rW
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
    return radii,rows,augmented

def equation(row,radii,p,req,scalar,dot,cross,detmetric,T):
    radii=row.get('_radii',radii)
    def length(u,v):
        n,k,_=req[tuple(sorted((u,v)))][0];return scalar(metric.chord(n,k))
    def sphere(v,origin,others):
        a,b=others[:2];u=sub(p[a],p[origin]);w=sub(p[b],p[origin]);uu,uw,ww=dot(u,u),dot(u,w),dot(w,w)
        G=uu*ww-uw*uw;ra,rb,rc=(radii[v][j] for j in (origin,a,b))
        ub=(ra-rb+uu)/2;wc=(ra-rc+ww)/2
        F=add(scale(u,ww*ub-uw*wc),scale(w,uu*wc-uw*ub));N=cross(u,w)
        H=detmetric*(ra*G-(ww*ub*ub-2*uw*ub*wc+uu*wc*wc))
        return F,N,G,H,ra
    if row['kind']=='one':
        v=row['vertices'][0];o,a,b,c=row['anchors'][:4];F,N,G,H,ra=sphere(v,o,[a,b]);C=sub(p[c],p[o])
        A=dot(F,C)-(ra+dot(C,C)-radii[v][c])*G/2;B=dot(N,C)
        value=A*A-H*B*B;grams=[G]
    else:
        v,w=row['vertices'];o=row['origin'];F,N,G,H,ra=sphere(v,o,[a for a in row['anchors'][0] if a!=o]);J,M,L,R,rb=sphere(w,o,[a for a in row['anchors'][1] if a!=o])
        A=dot(F,J)-(ra+rb-length(v,w))*G*L/2;B=dot(N,J);C=dot(F,M);D=dot(N,M)
        # Norm of A+B*x+C*y+D*x*y, x²=H, y²=R.
        U=A*A+B*B*H-R*(C*C+D*D*H);V=2*A*B-2*R*C*D
        value=U*U-H*V*V;grams=[G,L]
    for G in grams:
        g=T.norm(G)
        if not g:return None
        T.pole(g)
    return value

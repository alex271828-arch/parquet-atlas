"""Decide a signed fold sheet once a verified reference root pins its two angles."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from trivalent_metric import A,add,sub,scale,dot,cross,norm,sine,cosine,panel,anchored_face,chord


def at_fixed_folds(compiler,points,word,*,angles=None):
    """Follow the compiled exact face constructions for this word in the base frame.

    Return metric with the complete input-labeled points, excluded with one
    exact obstruction, or raise ValueError on an unsupported/inconsistent move.
    """
    raw={i:points[v] for i,v in enumerate(compiler.ids)} if angles is None else None
    P={};bounds=[]
    def reject(ix,msg,**kw):
        return 'excluded',dict(move=ix,reason=msg,**kw)
    def assign(v,p):
        if v in P and P[v]!=p:return False
        P[v]=p;return True
    def cos_corner(v,a,b):
        face,=[f for f in compiler.faces if v in f and {f[f.index(v)-1],f[(f.index(v)+1)%len(f)]}=={a,b}]
        return -cosine(2,len(face))
    def bar(x,y):
        return compiler.chords[tuple(sorted((x,y)))]
    for ix,(spec,k,rows,bars) in enumerate(compiler.moves):
        kind,a,b,c,v,h,i,j,l=spec
        if kind==0:
            labels=[rr[0] for rr in rows]
            for label,(x,y) in zip(labels,panel(len(labels))):P[label]=(x,y,A(0))
        elif kind==1:
            parent,child=compiler.folds[h]
            def normal(pts,tri,n):
                p,q,r=(pts[o] for o in tri)
                return scale(cross(sub(q,p),sub(r,q)),1/sine(2,n))
            if angles is None:
                E=sub(raw[b],raw[a]);N=normal(raw,[i,j,l],len(parent));M=normal(raw,child[:3],len(child))
                co=dot(N,M);si=-dot(cross(E,N),M)
                if norm(N)!=1 or norm(M)!=1 or norm(E)!=1 or co*co+si*si!=1:raise ValueError('Invalid reference fold')
            else:
                co,si=angles[h]
                if co*co+si*si!=1:raise ValueError('Invalid proposed fold')
            E=sub(P[b],P[a]);N=normal(P,[i,j,l],len(parent))
            M=sub(scale(N,co),scale(cross(E,N),si))
            turn=cross(M,scale(E,-1));q=child.index(b);cycle=child[q:]+child[:q]
            if cycle[1]!=a:raise ValueError('Invalid hinge')
            for label,(x,y) in zip(cycle,panel(len(cycle))):
                if not assign(label,add(P[b],add(scale(E,-x),scale(turn,y)))):
                    return reject(ix,'Inconsistent hinge vertex',label=label)
        elif kind in (2,3):
            if kind==3:
                u,w=sub(P[a],P[v]),sub(P[c],P[v]);den=2+2*dot(u,w)
                if den.sign()<=0 or norm(u)!=1 or norm(w)!=1:raise ValueError('Unresolved contact rays')
                alpha=2*(cos_corner(v,a,b)+cos_corner(v,b,c))
                candidate=add(P[v],sub(scale(add(u,w),alpha/den),sub(P[b],P[v])))
                if not assign(i,candidate):
                    return reject(ix,'Repeated contact mismatch',label=i,existing=[x.text() for x in P[i]],candidate=[x.text() for x in candidate])
            for v,a,b,c,_,_ in rows:
                f=next((f for f in compiler.faces if {a,b,c,v}<=set(f)),None)
                if f is None:raise ValueError('Unsupported affine panel')
                for u,t in combinations((a,b,c),2):
                    d=norm(sub(P[u],P[t]));expected=bar(u,t)
                    if d!=expected:return reject(ix,'Inconsistent affine anchors',pair=[u,t],value=d.text(),expected=expected.text())
                candidate=anchored_face(f,[a,b,c],P)[v]
                if not assign(v,candidate):return reject(ix,'Repeated panel mismatch',label=v)
        elif kind==4:
            x,y=sub(P[b],P[a]),sub(P[c],P[a]);N=cross(x,y);den=norm(N)
            if den.sign()<=0:raise ValueError('Degenerate sphere centers')
            r=bar(a,v);uu,uw,ww=norm(x),dot(x,y),norm(y)
            ub=(r-bar(b,v)+uu)/2;wc=(r-bar(c,v)+ww)/2
            foot=add(scale(x,(ww*ub-uw*wc)/den),scale(y,(uu*wc-uw*ub)/den))
            hh=(r-norm(foot))/den
            bounds.append(dict(lift=h,denominator=den.text(),height_squared=hh.text()))
            if hh.sign()<0:return reject(ix,'Negative squared sphere height',lift=h,value=hh.text(),steps=bounds)
            candidate=add(P[a],add(foot,scale(N,word[h]*hh.sqrt())))
            if not assign(v,candidate):return reject(ix,'Repeated sphere mismatch',label=v)
        else:raise ValueError('Unsupported move kind')
        for u,v,_ in bars:
            d=norm(sub(P[u],P[v]));expected=bar(u,v)
            if d!=expected:return reject(ix,'Closure bar excludes these exact angles',pair=[u,v],value=d.text(),expected=expected.text(),
                                        difference=(d-expected).text(),steps=bounds)
    if set(P)!=set(range(len(compiler.ids))):raise ValueError('Incomplete reconstructed body')
    for pair,expected in compiler.chords.items():
        u,v=pair;d=norm(sub(P[u],P[v]))
        if d!=expected:return reject(len(compiler.moves),'Nonregular face chord',pair=[u,v],value=d.text(),expected=expected.text(),difference=(d-expected).text())
    return 'metric',{compiler.ids[i]:point for i,point in P.items()}

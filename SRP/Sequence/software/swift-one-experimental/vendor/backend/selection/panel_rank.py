"""Differential witnesses for the unused bars of an arbitrary shared-panel program."""
from itertools import combinations
from random import Random
from time import monotonic
from flint import arb,ctx
from . import panels
from .rank import Jet,Irregular,variables,circle,classify_pairs,_schedule
from .square_rank import add,sub,scale,dot,cross


def program(faces,plan):
    """Compile exactly the angle, transfer and first-pivot choices of panels.prepare."""
    # Compiled coordinates have degrees 0: pure constants, 1: analytic Jet operations.
    seed=plan['coordinates'];base=faces[seed['base']];initial={}
    for v,(x,y) in zip(base,panels.template(len(base))):initial[v]=(x,y,arb(0))
    pi=arb.pi();alpha=lambda n:-(2*pi/n).cos()
    beta=alpha(len(base));sb=(2*pi/len(base)).sin()
    lengths={};cyclic={}
    for i,f in enumerate(faces):
        n=len(f);unit=arb(1)
        for j,v in enumerate(f):
            cyclic.setdefault(v,{})[f[j-1]]=(f[(j+1)%n],i)
            for t,u in enumerate(f[:j]):
                gap=min(j-t,n-j+t);ij=tuple(sorted((u,v)))
                lengths.setdefault(ij,unit if gap==1 else (gap*pi/n).sin()/(pi/n).sin())
    def L(a,b):return lengths[tuple(sorted((a,b)))]
    known=set(initial);seeds=[]
    for s in seed['stars']:
        o,e,b,x,y=(s[k] for k in ('o','e','f','x','y'))
        n=len(faces[s['side']]);al=alpha(n);si=(2*pi/n).sin()
        known.update([x,y]);ops=[]
        for fi,anc in [(s['side'],[o,e,x]),(s['other_side'],[o,b,y]),(s['opposite'],[o,x,y])]:
            for v in faces[fi]:
                if v not in known:
                    ops.append((v,*anc,*panels.affine(faces[fi],anc,v)));known.add(v)
        seeds.append((o,e,b,x,y,al,si,ops))
    steps=[]
    for op in plan['steps']:
        if op['op']=='panel':
            fi=op['face'];anc=op['anchors'];more=[(v,*anc,*panels.affine(faces[fi],anc,v)) for v in op['new']]
            steps.append(('panel',more))
        elif op['op']=='contact':
            o=op['center'];d=op['placed'];a,f1=cyclic[o][d];b,f2=cyclic[o][a];c,f3=cyclic[o][b]
            if cyclic[o][c][0]!=d:raise ValueError('Not a four-ray star')
            steps.append(('contact',o,a,b,c,d,alpha(len(faces[f2]))+alpha(len(faces[f3]))))
        elif op['op']=='sphere':
            v=op['vertex'];a,b,c=op['anchors'][0]
            r,rb,rc=L(a,v),L(a,b),L(a,c)
            s=(r*r+rb*rb-L(b,v)**2)/(2*r*rb);t=(r*r+rc*rc-L(c,v)**2)/(2*r*rc)
            steps.append(('sphere',v,a,b,c,r,rb,rc,s,t))
        else:raise ValueError('Unknown panel program operation')
    equations={tuple(r['bar']):int(r['prior_spheres']) for r in plan['closing_equations']}
    def fill(P,q):
        v,a,b,c,m,n=q;P[v]=add(P[a],add(scale(m,sub(P[b],P[a])),scale(n,sub(P[c],P[a]))))
    def evaluate(point,charts,word,need):
        P={k:tuple(Jet.of(x) for x in v) for k,v in initial.items()}
        variables_=variables(*point)
        for (o,e,f,x,y,al,si,ops),var,chart in zip(seeds,variables_,charts):
            U,V=sub(P[e],P[o]),sub(P[f],P[o])
            T=scale(1/sb,sub(V,scale(beta,U)));co,sn=circle(var,chart)
            X=add(scale(al,U),scale(si,add(scale(co,T),scale(sn,cross(U,T)))))
            Y=sub(scale((al+beta)/(1+dot(X,V)),add(X,V)),U)
            P[x]=add(P[o],X);P[y]=add(P[o],Y)
            for op in ops:fill(P,op)
        i=0
        for op in steps:
            if need<=P.keys():break
            if op[0]=='panel':
                for q in op[1]:fill(P,q)
            elif op[0]=='contact':
                _,o,a,b,c,d,sumdot=op;A,B,C=[sub(P[v],P[o]) for v in (a,b,c)]
                axis=add(A,C);y=sub(scale(2*sumdot/dot(axis,axis),axis),B)
                P[d]=add(P[o],y)
            else:
                _,v,a,b,c,r,rb,rc,al,be=op;u=scale(1/rb,sub(P[b],P[a]));n=scale(1/rc,sub(P[c],P[a]))
                g=dot(u,n);D=1-g*g
                if not D.value>0:raise Irregular
                foot=scale(1/D,add(scale(al-g*be,u),scale(be-g*al,n)))
                h=((1-al*al)*(1-be*be)-(g-al*be)*(g-al*be)).sqrt()
                y=add(foot,scale((1 if word&(1<<i) else -1)*h/D,cross(u,n)));i+=1
                P[v]=add(P[a],scale(r,y))
        return P
    return evaluate,equations,lengths


def witnesses(faces,plan,*,max_pairs=6,samples=32,max_words=48,seconds=1.25,precision=144):
    """Search the first distinct closure pairs in construction order, including singular failures.

    The result records an explicit partial-placement extension for each pair.
    No sampled point or singular failure establishes a whole-body decision.
    """
    start=monotonic();results=[];attempts=0;regular=0
    with ctx.workprec(precision):
        evaluate,equations,lengths=program(faces,plan)
        ordered=sorted(combinations(equations,2),key=lambda p:(max(equations[p[0]],equations[p[1]]),sum(equations[v] for v in p),p))
        requested=ordered[:max_pairs];untested=ordered[max_pairs:];remaining=set(requested)
        # Most schedules have fewer than ten binary lifts. One common word
        # selects a consistent branch for both residuals of each pair.
        for point,charts in _schedule(samples):
            if not remaining or (seconds and monotonic()-start>=seconds):break
            for pair in sorted(remaining):
                limit=1<<max(equations[e] for e in pair)
                words=range(limit) if limit<=max_words else sorted(Random(172).sample(range(limit),max_words))
                for word in words:
                    if seconds and monotonic()-start>=seconds:break
                    attempts+=1
                    try:P=evaluate(point,charts,word,set(pair[0])|set(pair[1]))
                    except Irregular:continue
                    regular+=1;jets={}
                    for e in pair:
                        u=sub(P[e[0]],P[e[1]]);jets[e]=dot(u,u)-lengths[e]*lengths[e]
                    cert=classify_pairs(jets,[pair])
                    if cert:
                        row=cert[0];row.update(charts=charts,sample=list(map(str,point)),word=word,chart_type='shared-panel prefix with first registered pivots')
                        results.append(row);remaining.remove(pair);break
    return dict(scope='Only open-sheet independence of actual unused signed chord residuals; untested pairs and singular samples are open.',
                requests=len(requested),attempts=attempts,regular=regular,witnesses=results,unwitnessed=sorted(remaining),untested=untested,
                precision_bits=precision,seconds=monotonic()-start)

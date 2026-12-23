"""Look outward from a disk prefix through a four-sector star to an equal-sphere closure."""
from itertools import combinations,permutations
from collections import defaultdict
from flint import arb,ctx

import geometric as geo
from transfers import alternating


def discover(plan):
    """Enumerate the first available one-lift, proper four-star, one-panel closure."""
    F,local=geo.whole_body_disk_map(plan['disk_faces'],plan)
    chord={};neighbors=defaultdict(dict);star=defaultdict(dict)
    for fi,f in enumerate(F):
        for i,j in combinations(range(len(f)),2):
            g=min(j-i,len(f)+i-j);key=(3,1) if g==1 else (len(f),g)
            a,b=f[i],f[j];chord[geo.edge(a,b)]=key;neighbors[a][b]=key;neighbors[b][a]=key
        for j,o in enumerate(f):star[o][f[j-1]]=(f[(j+1)%len(f)],fi)
    def squared(a,b):
        n,g=chord[geo.edge(a,b)];return arb(1) if g==1 else ((arb.pi()*g/n).sin()/(arb.pi()/n).sin())**2
    schedules=plan['schedule']['witness']['steps']
    for stage in range(1,len(schedules)+1):
        _,meta=geo.generate(plan['disk_faces'],plan,end=stage-1,pentagons=False)
        on={a for a,i in local.items() if i in meta['placed']}
        cand=[]
        for o,links in star.items():
            if o not in on or len(links)!=4:continue
            for a in sorted(links):
                mid,i=links[a];b,j=links[mid];missing,k=links[b];u,h=links[missing]
                if u!=a or not alternating([len(F[f]) for f in (i,j,k,h)]):continue
                if mid not in on or missing in on or sum(v in on for v in (a,b))!=1:continue
                aux,fixed=(a,b) if a not in on else (b,a)
                for anchors in combinations(sorted(v for v,key in neighbors[aux].items() if v in on and key==(3,1)),3):
                    pivot=next(((A,B,C) for A,B,C in permutations(anchors) if neighbors[A].get(B)==neighbors[A].get(C)==(3,1)),None)
                    if not pivot:continue
                    extended=on|{aux,missing}
                    for fi,F0 in enumerate(F):
                        if not {o,aux,missing}<=set(F0) or len(F0)<=3:continue
                        for tip in sorted(set(F0)-extended):
                            for apex in sorted(set(neighbors[tip])-extended-{tip}):
                                support=sorted(v for v,key in neighbors[apex].items() if key==(3,1) and v in extended|{tip})
                                for four in combinations(support,4):
                                    if tip not in four:continue
                                    ordered=next((q for q in permutations(four) if q[:2]==tuple(sorted(q[:2])) and neighbors[q[0]].get(q[1])==(3,1)),None)
                                    if not ordered:continue
                                    # Prefer a determinant with the most already fixed chords.
                                    fixed_pairs=sum(geo.edge(x,y) in chord for x,y in combinations(four,2))
                                    cand.append((-fixed_pairs,(o,mid,aux,fixed,missing,tip,apex,ordered,pivot,fi,i,j)))
        if cand:
            _,(o,mid,aux,fixed,missing,tip,apex,four,pivot,fi,i,j)=min(cand)
            alpha,beta=geo.affine(F[fi],[o,aux,missing],tip)
            ang=[-((2*arb.pi()/len(F[ii])).cos()) for ii in (i,j)]
            return dict(stage=stage,center=o,middle=mid,aux=aux,fixed=fixed,missing=missing,tip=tip,apex=apex,four=four,pivot=pivot,
                        panel=F[fi],panel_coefficients=(geo.literal(alpha),geo.literal(beta)),
                        twice_sector_sum=geo.literal(2*sum(ang)),on=on,local=local,chord=chord,squared=squared)
    return None


def compile_arm(rule):
    """Only the first lift has two signs. All angular, affine and sphere equations below are necessary."""
    r=rule;l=r['local'];K=r['on'];o,m,u,b,v,t=r['center'],r['middle'],r['aux'],r['fixed'],r['missing'],r['tip']
    A,B,C=r['pivot'];four=r['four'];fixed=r['chord'];value=r['squared']
    def old(i,j):
        if i==j:return 'V(C(0))'
        if geo.edge(i,j) in fixed:return 'V('+geo.literal(value(i,j))+')'
        if i not in K or j not in K:raise ValueError('Unexpected unavailable pair')
        return f'take(get({l[i]},{l[j]}))'
    body=['template<class V,class Take> bool early_arm(Take take){',
          'struct Restore{bool old=bad;~Restore(){bad=old;}}restore;',
          f'V tail={old(B,C)};if(finite(tail)&&tail.l>3)return false;',
          'DistanceLift<V> L(V(C(1)),V(C(1)),tail,C(1),C(1),C(1),true,true);',
          'if(!finite(L.n2)||L.n2.l<=0||!finite(L.r))return true;',
          'if(finite(L.h2)&&L.h2.u<0)return false;']
    targets=sorted({*four,m,b,o}-{u,v,t});target_index={p:k for k,p in enumerate(targets)}
    body+=['auto side=[&](int sign){','auto P=[&](int j){return Vec<V>{take(p[j].x),take(p[j].y),take(p[j].z)};};',
           f'auto N=cross(P({l[B]})-P({l[A]}),P({l[C]})-P({l[A]}));']
    D={}
    for i in targets:
        key=geo.edge(u,i)
        if key in fixed:D[key]=old(u,i);continue
        nm=f'du{target_index[i]}';D[key]=nm
        body+=[f'V {nm}=range<V>(I{{0,INF}});if(!L.extension({old(A,i)},{old(B,i)},{old(C,i)},C(1),dot(P({l[i]})-P({l[A]}),N),sign,{nm}))return false;']
    def get(i,j):
        if i==j or geo.edge(i,j) in fixed:return old(i,j)
        return D[geo.edge(i,j)] if {i,j}&{u,v,t} else old(i,j)
    body.append(f'V denom=V(C(4))-{get(u,b)};if(!finite(denom)||denom.l<=0)return true;V alpha=V({r["twice_sector_sum"]})/denom;')
    for k,i in enumerate(targets):
        if i in {o,u,v,t}:continue
        if geo.edge(v,i) in fixed:continue
        # Use |V-T|²=|O-T|²+1-2(T-O)·(V-O), with V-O=alpha*(U+B-2O)-(M-O).
        nm=f'dv{k}';D[geo.edge(v,i)]=nm
        body.append(f'V {nm}=V(C(2))+V(C(2))*{old(o,i)}-{old(m,i)}-alpha*(V(C(2))+V(C(2))*{old(o,i)}-{get(u,i)}-{old(b,i)});')
    a,beta=r['panel_coefficients']
    for k,i in enumerate(four):
        if i==t or geo.edge(t,i) in fixed:continue
        nm=f'dt{k}';D[geo.edge(t,i)]=nm
        body.append(f'V {nm}={get(o,i)}+{old(o,t)}+V({a})*({get(u,i)}-{get(o,i)}-{get(o,u)})+V({beta})*({get(v,i)}-{get(o,i)}-{get(o,v)});')
    for j,k in combinations(range(4),2):
        body.append(f'V g{j}{k}=V(C(1))-V(C(.5))*{get(four[j],four[k])};')
    # Schur complement at the known unit chord, g01=1/2.
    body+=['V k=V(C(.75));V x=k-sq(g02)-sq(g12)+g02*g12,y=k-sq(g03)-sq(g13)+g03*g13;',
           'if((finite(x)&&x.u<0)||(finite(y)&&y.u<0))return false;',
           'V z=k*g23-g02*g03-g12*g13+V(C(.5))*(g02*g13+g12*g03);',
           'V residual=x*y-sq(z);return !misses(residual,C(0));};return side(0)||side(1);}']
    return '\n'.join(body)


def inject(src,plan):
    with ctx.workprec(160):
        rule=discover(plan)
        if rule is None:return src,None
        entry=f"bool s{rule['stage']}(){{";assert src.count(entry)==1
        plain=compile_arm(rule)
        tests='if(!early_arm<I>([](auto z){return value(z);}))return false;'
        src=src.replace(entry,plain+'\n'+entry+tests)
    view={k:v for k,v in rule.items() if k not in ('local','on','chord','squared')}
    return src,view

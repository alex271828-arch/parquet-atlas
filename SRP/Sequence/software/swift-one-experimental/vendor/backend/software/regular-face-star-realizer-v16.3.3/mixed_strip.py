"""A seven-bar strip remains necessary when other regular polygons surround it."""
from itertools import combinations, permutations
import math

from flint import arb, ctx

UNIT=(0,1)


def edge(i,j):
    return tuple(sorted((i,j)))


def panel_chord(n,k):
    return (arb.pi()*k/n).sin()/(arb.pi()/n).sin()


def bound(x):
    """Use binary64 endpoints that Arb has verified enclose the exact value."""
    lo=math.nextafter(float(x.lower()),-math.inf)
    hi=math.nextafter(float(x.upper()),math.inf)
    if not (arb(lo)<x and arb(hi)>x):raise ArithmeticError('Unresolved constant bound')
    return (lo,hi)


class MixedCompiler:
    def __init__(self,base):
        self.base=base

    def compile(self,cycles,rule=None):
        faces,stars,edges=self.base.topology(cycles)
        strip,slots=self.base.chart(faces)
        labels={real:native for native,real in slots.items()}
        for v in sorted(stars):
            if v not in labels:labels[v]=next(i for i in range(64) if i not in labels.values())
        fs=[[labels[v] for v in f] for f in faces]
        chords={}
        for f in fs:
            for i,j in combinations(range(len(f)),2):
                gap=min(j-i,len(f)+i-j)
                key=edge(f[i],f[j]);kind=UNIT if gap==1 else (len(f),gap)
                if key in chords and chords[key]!=kind:raise ValueError('Conflicting regular-panel chord types')
                chords[key]=kind
        for v,a,b,c in ((18,10,5,25),(28,23,15,34),(19,25,18,31),(22,15,14,28)):
            if not all(chords.get(edge(v,x))==UNIT for x in (a,b,c)) or not all(chords.get(edge(a,x))==UNIT for x in (b,c)):
                raise ValueError('Strip does not have the required ear centers')
        kinds=sorted(set(chords.values()))
        with ctx.workprec(192):
            constants=[]
            liftable={UNIT}
            for n,k in kinds:
                r=arb(1) if (n,k)==UNIT else panel_chord(n,k)
                co=1-r*r/2
                # The three-unit-center case has a dedicated twin formula.
                can=bool(-1<co and co<1)
                if can:liftable.add((n,k))
                constants.append([bound(r*r),bound(co),bound((1-co*co).sqrt()) if can else (0.,0.)])
            ns=sorted({len(f) for f in fs if len(f)>=4})
            panel_factors=[bound(1+2*(2*arb.pi()/n).cos()) for n in ns]
        placed=set(slots);steps=[]
        endpoints={labels[v] for pair in rule['orbit'] for v in pair} if rule else set()
        nearby=set().union(*(set(f) for f in fs if len(f)>=4 and endpoints.intersection(f)
                             and len(placed.intersection(f))>=2))
        def add(v,op,args,parameter):
            steps.append(dict(vertex=v,op=op,args=list(args),parameter=parameter));placed.add(v)
        while placed!=set(labels.values()):
            # A necessary comparison becomes available once both of its endpoints
            # are placed. Prefer their panels while some orbit endpoint is missing.
            prefer=nearby if endpoints-placed else set()
            choices=[]
            for f in fs:
                if len(f)<4:continue
                for loop in (f,f[::-1]):
                    for i in range(len(f)):
                        g=loop[i:]+loop[:i]
                        if set(g[:3])<=placed and g[3] not in placed:
                            a,b,c,v=g[:4]
                            rank=(v not in prefer,0,v not in endpoints,v,a,b,c,len(f))
                            choices.append((rank,v,'panel',(a,b,c),ns.index(len(f))))
            for v in sorted(set(labels.values())-placed):
                known=[x for x in placed if edge(x,v) in chords]
                for a,b,c in permutations(known,3):
                    if not all(chords.get(edge(a,x))==UNIT for x in (b,c)):continue
                    if any(chords[edge(v,x)]!=UNIT for x in (a,b)):continue
                    k=chords[edge(v,c)]
                    if k not in liftable:continue
                    if k==UNIT and b>c:continue
                    rank=(v not in prefer,1,v not in endpoints,
                          0 if v in prefer else -len(known),v,a,b,c)
                    choices.append((rank,v,'twin' if k==UNIT else 'apex',(a,b,c),kinds.index(k)))
            if not choices:break
            _,v,op,args,k=min(choices)
            add(v,op,args,k)
        arcs={(v,f[(i+1)%len(f)]):f for f in fs for i,v in enumerate(f)}
        rank={v:i for i,v in enumerate([*sorted(slots),*(op['vertex'] for op in steps)])}
        hinges=[];ids={}
        for a,b in edges:
            i,j=labels[a],labels[b]
            points=[min((x for x in arcs[s,t] if x not in (i,j)),key=lambda x:rank.get(x,99)) for s,t in [(i,j),(j,i)]]
            ids[edge(a,b)]=len(hinges);hinges.append([i,j,*points])
        conditions=set()
        for v,fan in stars.items():
            groups=[ids[edge(v,w)] for w,_,_ in fan]
            sizes=tuple(len(faces[fi]) for _,_,fi in fan)
            if sizes in ((3,5,3,5),(5,3,5,3)) or len(fan)==3:conditions.update((h,) for h in groups)
            if len(fan)==5:conditions.update(tuple(sorted(s)) for s in combinations(groups,3))
        for group in self.base.forbidden_pairs(faces,stars):
            conditions.add(tuple(sorted(ids[edge(*x)] for x in group)))
        return dict(labels=labels,strip=strip,steps=steps,core=sorted(slots),lengths=[[*p,kinds.index(k)] for p,k in chords.items()],
                    hinges=hinges,conditions=sorted(conditions),reached=len(placed),faces=fs,
                    chord_types=kinds,chord_constants=constants,panel_sizes=ns,panel_factors=panel_factors)

    @staticmethod
    def header(model):
        def array(name,rows,size):return 'static const int '+name+'[]['+str(size)+']={'+','.join('{'+','.join(map(str,v))+'}' for v in rows)+'};\n'
        def bounds(name,rows):return 'static constexpr double '+name+'[][2]={'+','.join('{'+lo.hex()+','+hi.hex()+'}' for lo,hi in rows)+'};\n'
        typ={'twin':0,'apex':1,'panel':2}
        out=array('hinge_edges',model['hinges'],4)+array('hinge_conditions',[list(g)+[-1]*(3-len(g)) for g in model['conditions']],3)
        out+=array('chord_rows',model['lengths'],3)+array('next_vertices',[[typ[s['op']],s['vertex'],*s['args'],s['parameter']] for s in model['steps']],6)
        for i,name in enumerate(('chord_range','chord_cos','chord_sin')):
            out+=bounds(name,[data[i] for data in model['chord_constants']])
        return out+bounds('panel_factor',model['panel_factors'])


def native_source(code,replace_once):
    # The original three pentagon seed lifts stay unchanged. Extra target
    # vertices use the distances and angles of the *target's* actual panels.
    tag='bool extend_step(int index, const vector<Tet>& ws, int limit){'
    apex='''V panel_apex(V p,V q,V r,int sign,int k){
 V e=sub(q,p),f=sub(r,p);
 S co(I{chord_cos[k][0],chord_cos[k][1]}),si(I{chord_sin[k][0],chord_sin[k][1]});
 S dot=clamp(dotp(e,f),(cs60*co-ss60*si).l,(cs60*co+ss60*si).u);
 S gram=C(1)-sq(dot);if(!finite(gram)||gram.l<=0)throw Unknown{};
 S h=rad(gram-sq(cs60)-sq(co)+C(2)*dot*cs60*co);
 return add(p,mul(C(1)/gram,add(add(mul(cs60-dot*co,e),mul(co-dot*cs60,f)),mul(C(sign)*h,crossp(e,f)))));
}
'''
    code=replace_once(code,tag,apex+tag)
    code=replace_once(code,'goal=r[2]==1?C(1):I(sq(phi));','goal={chord_range[r[2]][0],chord_range[r[2]][1]};')
    code=replace_once(code,'else if(op[0]==1){S s,co;P[v]=apex(P[a],P[b],P[c],sign,s,co);}',
                      'else if(op[0]==1)P[v]=panel_apex(P[a],P[b],P[c],sign,op[5]);')
    return replace_once(code,'else P[v]=add(P[a],mul(phi,sub(P[c],P[b])));',
                        'else P[v]=add(P[a],mul(S(I{panel_factor[op[5]][0],panel_factor[op[5]][1]}),sub(P[c],P[b])));')

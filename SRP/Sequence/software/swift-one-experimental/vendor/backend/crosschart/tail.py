"""Generate a necessary regular-panel extension from an arbitrary set of placed vertex labels."""
from collections import defaultdict
from itertools import combinations
from flint import arb,ctx

def constant(x):
    import math
    lo=math.nextafter(float(x.lower()),-math.inf); hi=math.nextafter(float(x.upper()),math.inf)
    return 'I{'+repr(lo)+','+repr(hi)+'}'
def expr(x):
    for s in (0,1,-1):
        if x==s:return f'A({s})'
    return 'A('+constant(x)+')'
def template(n):
    angle=2*arb.pi()/n;c,s=angle.cos(),angle.sin();x,y=arb(0),arb(0);dx,dy=arb(1),arb(0);q=[]
    for _ in range(n):
        q.append((x,y));x,y=x+dx,y+dy;dx,dy=c*dx-s*dy,s*dx+c*dy
    return q
def affine(f,abc,v):
    q=template(len(f));a,b,c,d=[q[f.index(i)] for i in (*abc,v)]
    p=[b[i]-a[i] for i in (0,1)];r=[c[i]-a[i] for i in (0,1)];t=[d[i]-a[i] for i in (0,1)]
    det=p[0]*r[1]-p[1]*r[0]
    return ((t[0]*r[1]-t[1]*r[0])/det,(p[0]*t[1]-p[1]*t[0])/det)
def key(i,j):return tuple(sorted((i,j)))

# If y is the unknown hub relative to o, its three prescribed dot products
# imply det(M)y=adj(M)b, including when the three anchor rows are singular.
FAN_CODE = """
static bool four_anchor(P o,P a0,P b0,P c0,A r0,A r1,A r2,A r3){
    P a=neg(a0,o),b=neg(b0,o),c=neg(c0,o);
    P u=cp(b,c),v=cp(c,a),w=cp(a,b);
    A h1=(r0+n2(a)-r1)/A(2),h2=(r0+n2(b)-r2)/A(2),h3=(r0+n2(c)-r3)/A(2);
    P numerator=sum(times(h1,u),sum(times(h2,v),times(h3,w)));
    return !nonzero((n2(numerator)-r0*square(dp(a,u))).range);
}
static bool four_unit(P o,P a0,P b0,P c0){
    P a=neg(a0,o),b=neg(b0,o),w=neg(c0,o);
    A g=dp(a,b);
    if(!clip(g,{-.5,1}))return false;
    A s=dp(sum(a,b),w)-(A(1)+g)*n2(w),t=dp(cp(a,b),w);
    return !nonzero(((A(1)-g)*square(s)-A(2)*(A(1)+A(2)*g)*square(t)).range);
}
"""

class GeometricClosures:
    """Emit an additional necessary equation only when its arguments are known."""
    def __init__(self,faces,lengths,metric,seed_faces):
        self.faces=faces
        self.lengths=lengths
        self.metric=metric
        self.fixed=set(seed_faces)
        self.neighbors=defaultdict(set)
        for a,b in lengths:
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        self.corners=set()
        self.triples={}
        self.checked=set()

    def unit(self,i,j):
        return self.metric.get(key(i,j),(0,0))[1]==1

    def unit_order(self,v,anchors):
        if not all(self.unit(v,t) for t in anchors):return None
        for o in anchors:
            sides=[t for t in anchors if self.unit(o,t)]
            if len(sides)>=2:
                a,b=sides[:2]
                c=next(t for t in anchors if t not in (o,a,b))
                return o,a,b,c
        return None

    def equations(self,known):
        checks=[];details=[]
        for fi,f in enumerate(self.faces):
            if len(f)<4 or fi in self.fixed:continue
            for j,o in enumerate(f):
                a,b=f[j-1],f[(j+1)%len(f)];ij=key(a,b)
                if ij in self.corners or not {a,o,b}<=known:continue
                self.corners.add(ij);ang=-(2*arb.pi()/len(f)).cos()
                checks.append(f'if(nonzero((dp(neg(p[{a}],p[{o}]),neg(p[{b}],p[{o}]))-{expr(ang)}).range))return false;')
                details.append(dict(kind='face_corner',face=fi,center=o,tips=[a,b],equivalent_bar=list(ij),angle_pi=[len(f)-2,len(f)]))
        for v,nb in self.neighbors.items():
            if v in known:continue
            available=sorted(nb&known)
            if len(available)<4:continue
            if v not in self.triples:
                def priority(t):
                    fixed=any(set(t)<=set(f) for f in self.faces)
                    unit=sum(self.unit(i,j) for i,j in combinations(t,2))
                    return -int(all(self.unit(v,i) for i in t) and unit>=2),-int(fixed),-unit,t
                self.triples[v]=min(combinations(available,3),key=priority)
            triple=self.triples[v]
            for extra in available:
                if extra in triple or (v,extra) in self.checked:continue
                self.checked.add((v,extra));Q=sorted((*triple,extra))
                # A single regular panel already gives this five-point configuration.
                if any({v,*Q}<=set(f) for f in self.faces):continue
                order=self.unit_order(v,Q)
                if order is None:
                    order=Q;rr=[self.lengths[key(v,j)] for j in order]
                    args=','.join([*(f'p[{j}]' for j in order),*(expr(r*r) for r in rr)])
                    checks.append(f'if(!four_anchor({args}))return false;')
                    form='adjugate_radius'
                else:
                    args=','.join(f'p[{j}]' for j in order)
                    checks.append(f'if(!four_unit({args}))return false;')
                    form='unit_gram'
                details.append(dict(kind='four_anchor',hub=v,anchors=list(order),form=form,
                                    radius_face_chords=[self.metric[key(v,j)] for j in order]))
        return checks,details

def compiler(fs,start,limit=12,*,incoming=None,seed_faces=()):
    lengths={};metric={};stars=defaultdict(dict);universe=set().union(*map(set,fs))
    for fi,f in enumerate(fs):
        n=len(f)
        for i,o in enumerate(f):
            stars[o][f[i-1]]=(f[(i+1)%n],fi)
            for j in range(i):
                v=f[j];g=min(i-j,n-i+j);ij=key(o,v)
                if ij not in lengths:
                    lengths[ij]=arb(1) if g==1 else (arb.pi()*g/n).sin()/(arb.pi()/n).sin()
                    metric[ij]=(n,g)
    def bar(a,b):return lengths[key(a,b)]
    def distcheck(i,j):
        return f'if(nonzero((distance(p[{i}],p[{j}])-{expr(bar(i,j)*bar(i,j))}).range))return false;'
    current=set(start);blocks=[];plan=[];lifts=0
    closures=GeometricClosures(fs,lengths,metric,seed_faces)
    initial,details=closures.equations(current)
    if incoming is not None:incoming.extend(details)

    while current!=universe:
        op=None
        for fi,face in enumerate(fs):
            known=sorted(set(face)&current);new=sorted(set(face)-current)
            if len(known)>=3 and new:
                op=('panel',fi,known[:3],new);break
        if op is None:
            for o,adj in stars.items():
                if len(adj)!=4 or o not in current:continue
                ray=min(adj);cyc=[];panels=[]
                for _ in range(4):
                    cyc.append(ray);ray,fi=adj[ray];panels.append(fi)
                for i in range(4):
                    a,b,c,d=(cyc[(i+h)%4] for h in range(4))
                    n,m,n2,m2=(len(fs[panels[(i+h)%4]]) for h in range(4))
                    if (n,m)!=(n2,m2) or {n,m}!={3,5}:continue
                    if {a,b,c}<=current and d not in current:
                        op=('contact',o,a,b,c,d,n,m);break
                if op:break
        if op is None:
            if lifts>=limit:break
            candidates=[]
            for v in sorted(universe-current):
                neigh=sorted(k for k in current if key(k,v) in lengths)
                choices=[]
                for a in neigh:
                    for b,c in combinations([q for q in neigh if q!=a and key(a,q) in lengths],2):
                        r,r1,r2=bar(v,a),bar(a,b),bar(a,c)
                        bdot=(r*r+r1*r1-bar(v,b)*bar(v,b))/(2*r*r1)
                        cdot=(r*r+r2*r2-bar(v,c)*bar(v,c))/(2*r*r2)
                        if bdot>1 or bdot<-1 or cdot>1 or cdot<-1:continue
                        score=(int(abs(abs(float(bdot))-abs(float(cdot)))>0.01),int(key(b,c) in lengths),int(r==1)+int(r1==1)+int(r2==1))
                        choices.append((score,a,b,c,bdot,cdot))
                if choices:
                    unlock=sum(len(set(f)&current)==2 and v in f and len(f)>3 for f in fs)
                    choices.sort(key=lambda q:q[0],reverse=True)
                    candidates.append(((unlock,len(neigh),choices[0][0],-v),v,choices))
            if not candidates:break
            score,v,choices=max(candidates,key=lambda q:q[0]);op=('sphere',v,choices);lifts+=1
        old=set(current);lines=[]
        if op[0]=='panel':
            _,fi,anc,new=op;a,b,c=anc
            for v in new:
                k,l=affine(fs[fi],anc,v)
                lines.append(f'p[{v}]=sum(p[{a}],sum(times({expr(k)},neg(p[{b}],p[{a}])),times({expr(l)},neg(p[{c}],p[{a}]))));')
            current.update(new); rec=dict(op='panel',face=fi,anchors=anc,new=new)
        elif op[0]=='contact':
            _,o,a,b,c,v,n,m=op
            m1=-(2*arb.pi()/n).cos();m2=-(2*arb.pi()/m).cos()
            dotfloor=m1*m2-((1-m1*m1)*(1-m2*m2)).sqrt()
            lines+= [f'P axis=sum(neg(p[{a}],p[{o}]),neg(p[{c}],p[{o}]));',
                     f'A den=n2(axis);if(!clip(den,{constant((2+2*dotfloor).union(arb(4)))}))return false;',
                     'if(den.range.l<=0)return true;',
                     f'p[{v}]=sum(p[{o}],neg(times({expr(2*(m1+m2))}/den,axis),neg(p[{b}],p[{o}])));']
            current.add(v);rec=dict(op='contact',center=o,placed=v)
        else:
            _,v,choices=op;rec=dict(op='sphere',vertex=v,anchors=[list(row[1:4]) for row in choices[:3]])
            lines+=['Ray r;P base;A rad;']
            for ix,(_,a,b,c,bdot,cdot) in enumerate(choices[:3]):
                prefix='' if ix==0 else 'if(!r.state)'
                lines+= [prefix+'{'+f'base=p[{a}];rad={expr(bar(v,a))};',
                         f'r=rays(times({expr(1/bar(a,b))},neg(p[{b}],base)),times({expr(1/bar(a,c))},neg(p[{c}],base)),{constant(bdot)},{constant(cdot)});',
                         'if(r.state<0)return false;}']
            lines+=['if(!r.state)return true;','for(int sign:{-1,1}){',f'p[{v}]=sum(base,times(rad,signray(r,sign)));']
            current.add(v)
        new=current-old
        # Fundamental bars are input constraints unused by the selected ordinary construction.
        # This is only a support count; algebraic independence is a separate test.
        if op[0]=='sphere':
            _,v,choices=op
            used={key(v,w) for w in choices[0][1:4]}
        elif op[0]=='panel':
            used={key(v,w) for v in new for w in (*anc,*new) if v!=w}
        else:
            used={q for q in metric if any(set(q)<=set(f) and o in f for f in fs)}
        rec['closure_bars']=[list(q) for q in sorted(metric) if set(q)<=current and set(q)&new and q not in used]
        checks=[distcheck(i,j) for i,j in sorted(metric) if {i,j}<=current and {i,j}&new]
        additional,details=closures.equations(current)
        rec['geometric_closures']=details
        checks.extend(additional)
        if op[0]=='sphere':
            lines+=[s.replace('return false;','continue;') for s in checks]+['if(NEXT)return true;','}return false;']
        else:lines+=checks+['return NEXT;']
        plan.append(rec);blocks.append(lines)
    body=[f'using Positions=std::array<P,{max(universe)+1}>;',FAN_CODE,
          'static bool initial_geometry(const Positions& p){'+'\n'.join(initial)+'return true;}']
    for index in reversed(range(len(blocks))):
        nxt=f'step_{index+1}(p)' if index+1<len(blocks) else 'true'
        body.append(f'static bool step_{index}(Positions& p){{\n'+'\n'.join(blocks[index]).replace('NEXT',nxt)+'\n}')
    return '\n'.join(body),plan,sorted(current)
BASE_KEYS=('o','j','u','v','k','lx','la','lb','ly','rx','ra','rb','ry')
EXTRA_KEYS=('h','l','r','s','ll','rr','cap')
def square_tail(fs,m,limit=12):
    base=[m[k] for k in BASE_KEYS];extra=[m[k] for k in EXTRA_KEYS];start=base+extra
    if len(start)!=len(set(start)):raise ValueError('Non-distinct input roles')
    incoming=[]
    with ctx.workprec(192):
        code,plan,reachable=compiler(fs,start,limit,incoming=incoming)
    if plan:plan[0]['incoming_geometric_closures']=incoming
    setup='\n'.join([f'p[{i}]=base[{j}];' for j,i in enumerate(base)]+
         [f'p[{i}]={v};' for i,v in zip(extra,('h','l','r','s','ll','rr','cap'))])
    body=code+'\nstatic bool extra_extension(const P *base,P h,P l,P r,P s,P ll,P rr,P cap,int word){Positions p{};\n'+setup+'\nreturn initial_geometry(p) && '+('step_0(p)' if plan else 'true')+';}\n'
    return body,plan,reachable

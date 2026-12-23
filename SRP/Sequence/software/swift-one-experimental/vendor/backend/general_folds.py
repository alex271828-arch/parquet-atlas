"""Two independent physical hinges followed by face completion and measured sphere lifts."""
from collections import defaultdict, Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from time import monotonic
import hashlib,json
from flint import arb,ctx
from general_routes import face_key,save,summary

def pair(a,b):return tuple(sorted((a,b)))

def incidences(faces):
    metric={};edges=defaultdict(list)
    for i,f in enumerate(faces):
        for j,a in enumerate(f):
            edges[pair(a,f[(j+1)%len(f)])].append(i)
            for k,b in enumerate(f[:j]):
                # One checked prescription is necessary even if another
                # panel supplies a conflicting prescription for this chord.
                metric.setdefault(pair(a,b),(len(f),min(j-k,len(f)-j+k)))
    return metric,edges

def chart_plan(faces,max_lifts=4,hinges=None,max_extension_lifts=12):
    """Search short two-hinge chains or forks. A chosen chart alone covers every body."""
    metric,edges=incidences(faces);vertices=set().union(*map(set,faces));plans=[]
    wanted={pair(*h) for h in hinges} if hinges is not None else None
    def chordset(f):return set(map(lambda ab:pair(*ab),combinations(f,2)))
    for start,base in enumerate(faces):
        # The first two faces undergo distinct rotations. A fork and a chain
        # are both allowed, with a common pinned face for every placement.
        for first in edges:
            if start not in edges[first] or len(edges[first])!=2 or wanted and first not in wanted:continue
            n1=next(i for i in edges[first] if i!=start)
            if set(base)&set(faces[n1])!=set(first):continue
            for middle in (start,n1):
                for second in edges:
                    if first==second or middle not in edges[second] or len(edges[second])!=2 or wanted and second not in wanted:continue
                    n2=next(i for i in edges[second] if i!=middle)
                    if n2 in (start,n1) or (set(base)|set(faces[n1]))&set(faces[n2])!=set(second):continue
                    if middle==start and n1>n2:continue
                    known=set(base)|set(faces[n1])|set(faces[n2])
                    used=chordset(base)|chordset(faces[n1])|chordset(faces[n2])
                    steps=[['base',start],['fold',start,n1,list(first)],['fold',middle,n2,list(second)]]
                    sphere_count=0
                    while True:
                        closures=sorted(k for k in metric if k[0] in known and k[1] in known and k not in used)
                        if len(closures)>=2:
                            plans.append(((sphere_count,-len(closures),len(steps),start,first,second),dict(route='two_hinges',faces_sha256=face_key(faces),
                                hinges=[list(first),list(second)],steps=steps[:],closures=list(map(list,closures)),
                                selected_equations=list(map(list,closures[:2])),signed_lifts=sphere_count,
                                covered_vertices=sorted(known),jacobian_rank='not asserted')))
                            break
                        newpanel=next(((i,sorted(known&set(f))) for i,f in enumerate(faces)
                                        if set(f)-known and len(known&set(f))>=3),None)
                        if newpanel:
                            fi,anc=newpanel;old=known.copy();known.update(faces[fi]);used|={k for k in chordset(faces[fi]) if not set(k)<=old}
                            steps.append(['panel',fi,anc[:3]]);continue
                        if sphere_count>=max_lifts:break
                        best=None
                        for v in sorted(vertices-known):
                            anc=sorted(w for w in known if pair(v,w) in metric)
                            if len(anc)<3:continue
                            # Prefer a triple belonging to a completed regular face;
                            # every such triple is uniformly noncollinear.
                            candidates=list(combinations(anc,3))
                            viable=next((t for t in candidates if any(set(t)<=set(f) for f in faces)),candidates[0])
                            score=(len(anc),sum(len(set(f)&known)>=2 for f in faces if v in f),-v)
                            if best is None or score>best[0]:best=score,v,viable
                        if best is None:break
                        _,v,anc=best;sphere_count+=1;steps.append(['sphere',v,list(anc)])
                        used.update(pair(v,j) for j in anc);known.add(v)
    if not plans:return None
    # Among equally early equation pairs, prefer a chart whose rigid
    # extension reaches the full body. Compute the tail once per known set.
    first_cost=min((s[0],s[2]) for s,p in plans)
    cache={};best=None
    for score,candidate in plans:
        if (score[0],score[2])!=first_cost:continue
        known_key=tuple(candidate['covered_vertices'])
        if known_key not in cache:
            extended=set(known_key);tail=[];lifts=0
            while extended!=vertices:
                q=next(((i,sorted(extended&set(f))[:3]) for i,f in enumerate(faces)
                        if set(f)-extended and len(set(f)&extended)>=3),None)
                if q:
                    i,anc=q;tail.append(['panel',i,anc]);extended.update(faces[i]);continue
                if lifts>=max_extension_lifts:break
                options=[]
                for w in sorted(vertices-extended):
                    anc=sorted(x for x in extended if pair(x,w) in metric)
                    if len(anc)>=3:
                        pivot=next((a for a in combinations(anc,3) if any(set(a)<=set(f) for f in faces)),tuple(anc[:3]))
                        options.append((-len(anc),w,pivot))
                if not options:break
                _,w,pivot=min(options);tail.append(['sphere',w,list(pivot)]);extended.add(w);lifts+=1
            cache[known_key]=tail,sorted(extended),lifts
        tail,reached,lifts=cache[known_key]
        rank=(len(reached)!=len(vertices),-len(reached),lifts,score)
        if best is None or rank<best[0]:
            winner=dict(candidate,extension_steps=tail,extension_vertices=reached,
                        extension_lifts=lifts,extension_lift_limit=max_extension_lifts)
            best=rank,winner
    return best[1]

class Impossible(Exception):pass
class Unresolved(Exception):pass

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(k,p):return tuple(k*x for x in p)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def squares(p):return sum(x**2 for x in p)

def geom(faces):
    metric,_=incidences(faces);shapes={}
    for n in set(map(len,faces)):
        pts=[(arb(0),arb(0))];edge=(arb(1),arb(0));ss,cc=(arb(2)/n).sin_cos_pi()
        for j in range(n-1):
            pts.append(add(pts[-1],edge))
            edge=(edge[0]*cc-edge[1]*ss,edge[0]*ss+edge[1]*cc)
        shapes[n]=(pts,-cc,ss)
    lengths={k:arb(1) if j==1 else squares(sub(shapes[n][0][j],shapes[n][0][0])) for k,(n,j) in metric.items()}
    return shapes,lengths

def barycentric(P,face,abc,shape):
    a,b,c=(shape[face.index(w)] for w in abc);S,T=sub(b,a),sub(c,a);den=S[0]*T[1]-S[1]*T[0]
    if not den.is_finite() or den.contains(0):raise Unresolved
    A,B,C=(P[w] for w in abc)
    for w,X in zip(face,shape):
        if w in P:continue
        U=sub(X,a);k=(U[0]*T[1]-U[1]*T[0])/den;l=(S[0]*U[1]-S[1]*U[0])/den
        P[w]=add(A,add(mul(k,sub(B,A)),mul(l,sub(C,A))))

def box(i,d):return arb((2*i+1-(1<<d),-d),(1,-d))
def angular(t,chart):
    den=1+(t**2).nonnegative_part()
    return ((-1 if chart else 1)*(1-t**2)/den,2*t/den)

def possible(faces,plan,shapes,lengths,charts,t,d,word,counts):
    cs=[angular(box(i,d),ch) for i,ch in zip(t,charts)];fold=0;lift=0;P={}
    try:
        for kind,*args in plan['steps']:
            if kind=='base':
                f=faces[args[0]];P.update((v,(*p,arb(0))) for v,p in zip(f,shapes[len(f)][0]))
            elif kind=='fold':
                src,dst,(a,b)=args;f,g=faces[src],faces[dst]
                def adjacent(face):
                    j=face.index(a);return next(v for v in (face[j-1],face[(j+1)%len(face)]) if v!=b)
                x=adjacent(f);y=adjacent(g)
                _,cf,sf=shapes[len(f)];_,cg,sg=shapes[len(g)]
                axis=sub(P[b],P[a]);v=mul(1/sf,sub(sub(P[x],P[a]),mul(cf,axis)))
                co,si=cs[fold];fold+=1;normal=add(mul(co,v),mul(si,cross(axis,v)))
                P[y]=add(P[a],add(mul(cg,axis),mul(sg,normal)))
                barycentric(P,g,[a,b,y],shapes[len(g)][0])
            elif kind=='panel':
                which,abc=args;barycentric(P,faces[which],abc,shapes[len(faces[which])][0])
            else:
                w,(a,b,c)=args;A=P[a];u=sub(P[b],A);v=sub(P[c],A);n=cross(u,v);D=squares(n)
                uu,vv,uv=squares(u),squares(v),dot(u,v);r=lengths[pair(w,a)]
                e=(r+uu-lengths[pair(w,b)])/2;f=(r+vv-lengths[pair(w,c)])/2
                disc=r*D-vv*(e**2)+2*uv*e*f-uu*(f**2)
                if disc<0:raise Impossible
                if not D>0:raise Unresolved
                h=disc.nonnegative_part().sqrt()/D
                if word>>lift&1:h=-h
                lift+=1
                P[w]=add(A,add(mul((vv*e-uv*f)/D,u),add(mul((uu*f-uv*e)/D,v),mul(h,n))))
            for a,b in plan['closures']:
                if a in P and b in P:
                    residual=squares(sub(P[a],P[b]))-lengths[pair(a,b)]
                    if residual.is_finite() and not residual.contains(0):
                        counts['closing_chord']+=1;return False
    except Impossible:counts['imaginary_sphere']+=1;return False
    except Unresolved:counts['unresolved_pivot']+=1;return True
    return True

def fold_solve(faces,selection,out,deadline,max_depth,max_cells,max_words,old=None):
    # Recompile the exact selected pair, so a caller cannot supply unverified
    # equations or omit an edge incidence by constructing a plan dictionary.
    valid=chart_plan(faces,selection['signed_lifts'],selection['hinges'],selection['extension_lift_limit'])
    if selection!=valid:raise ValueError('The two hinge schedule is not justified by this face list')
    words=1<<selection['signed_lifts']
    if words>max_words:return summary('open',[],['Sign count exceeds the work allowance.'])
    signs=(1<<words)-1;queue=deque((a,b,0,0,0,signs) for a in (0,1) for b in (0,1))
    keep=[];cuts=[];inspected=0;counts=Counter();previous_tests=0
    if old and old.get('ledger_sha256'):
        ledger=out/'fold-cover.json'
        if old['ledger_sha256']!=hashlib.sha256(ledger.read_bytes()).hexdigest():raise ValueError('Changed fold frontier')
        prior=json.loads(ledger.read_bytes())
        if prior['plan']!=selection:raise ValueError('Different saved hinge schedule')
        cuts=prior['excluded'];counts.update(prior['reasons']);previous_tests=prior['boxes_tested']
        queue=deque(tuple(r) for r in prior['pending']);keep=prior['at_depth'][:]
        if not queue:max_depth=max(max_depth,prior['target_depth']+1)
        if max_depth>prior['target_depth']:
            for a,b,d,x,y,mask in keep:
                queue.extend((a,b,d+1,2*x+i,2*y+j,mask) for i in (0,1) for j in (0,1))
            keep=[]
        else:max_depth=prior['target_depth']
    with ctx.workprec(144):
        shapes,lengths=geom(faces)
        while queue and inspected<max_cells and (deadline is None or monotonic()<deadline):
            a,b,d,x,y,mask=queue.popleft();inspected+=1;left=mask
            for w in range(words):
                if left>>w&1 and not possible(faces,selection,shapes,lengths,(a,b),(x,y),d,w,counts):left^=1<<w
            if left!=mask:cuts.append([a,b,d,x,y,mask^left])
            if not left:continue
            if d>=max_depth:keep.append([a,b,d,x,y,left]);continue
            queue.extend((a,b,d+1,2*x+i,2*y+j,left) for i in (0,1) for j in (0,1))
    frontier=keep+list(queue);area=sum((Fraction(1,4*4**r[2]) for r in frontier),Fraction(0))
    signed=sum((Fraction(r[5].bit_count(),4*words*4**r[2]) for r in frontier),Fraction(0))
    save(out/'fold-cover.json',dict(plan=selection,scope='All two circles and sign words, necessary whole-body constraints only.',boxes_tested=previous_tests+inspected,target_depth=max_depth,sign_words=words,
         remaining_area=str(area),remaining_signed_fraction=str(signed),reasons=dict(counts),excluded=cuts,at_depth=keep,pending=list(queue),frontier=frontier))
    return dict(summary('open' if frontier else 'absent',[],['Isolate surviving fold intersections and extend them to whole-body geometry.'] if frontier else []),
                evidence=['fold-cover.json'],ledger_sha256=hashlib.sha256((out/'fold-cover.json').read_bytes()).hexdigest(),remaining_boxes=len(frontier),remaining_signed_fraction=str(signed))

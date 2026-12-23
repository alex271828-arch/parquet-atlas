"""Select two fold seeds and compile necessary shared-sheet closure tests from face cycles."""
import argparse
import hashlib
from fractions import Fraction
from itertools import combinations, islice
import json
from math import comb
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
OUTPUTS = HERE.parents[1]
V11 = OUTPUTS/'regular-face-structural-v11'
sys.dont_write_bytecode = True
sys.path.insert(0, str(V11/'algebra'))
from fold_circuit import Folds, topology
from obstruction import fiber
from signs import forbidden_pairs, restrictions
import sympy as sp


def normalized(cycles):
    """Use integer vertex indices internally and retain their input labels."""
    if not isinstance(cycles,list) or any(not isinstance(f,list) for f in cycles):
        raise ValueError('Expected a list of face cycles')
    kinds={type(v) for f in cycles for v in f}
    if kinds not in ({int},{str}):
        raise ValueError('Use uniformly integer or uniformly string labels')
    labels = sorted({v for f in cycles for v in f})
    mapping = {v:i for i,v in enumerate(labels)}
    return [[mapping[v] for v in f] for f in cycles], labels


def alternating(faces,star):
    sizes = tuple(len(faces[f]) for _,_,f in star)
    return (len(sizes) == 4 and sizes[:2] == sizes[2:]
            and Fraction(1,sizes[0])+Fraction(1,sizes[1]) > Fraction(1,2))


class PairFolds(Folds):
    """Transfer opposite and adjacent folds of an exposed simple spherical isogram."""
    def __init__(self,faces,seed):
        # Reuse the fan and seed construction, but supply corner constants for
        # every regular n-gon, including angles a CAS cannot put into radicals.
        super().__init__([],seed)
        self.corner_constants={}
        c=self.c
        for n in sorted(set(map(len,faces))):
            if n<3:
                raise ValueError('Every face must have at least three vertices')
            # Im((X+i)^n). Its n-1 simple roots are cot(j*pi/n), 1 <= j < n.
            # The largest is the physical half-angle constant cot(pi/n).
            coeff=[comb(n,k)*(-1)**((k-1)//2) if k%2 else 0 for k in range(1,n+1)]
            self.corner_constants[n]=dict(coefficients=coeff,selector='largest real root')
            t=c.one if n==4 else c.var(f'corner_{n}')
            square=self.mul(t,t)
            den=self.add(c.one,square)
            self.angles[n]=self.div(self.sub(c.one,square),den),self.div(self.mul(c.two,t),den)

    def contact(self,faces,v,star):
        edges = [tuple(sorted((v,a))) for a,_,_ in star]
        j = next(i for i,e in enumerate(edges) if e in self.known)
        co,si = self.known[edges[j]]
        c = self.c
        sizes = [len(faces[f]) for _,_,f in star[:2]]
        halves = [self.div(self.angles[n][1],self.add(c.one,self.angles[n][0])) for n in sizes]
        product = self.mul(*halves)
        k = self.div(self.sub(c.one,product),self.add(c.one,product))
        # tan(delta/2)*tan(next_delta/2)=k. This form also stays finite at chart ends.
        a = self.sub(c.one,co)
        b = self.mul(self.mul(k,k),self.add(c.one,co))
        den = self.add(a,b)
        partner = self.div(self.sub(a,b),den),self.div(self.mul(c.two,self.mul(k,si)),den)
        for i,e in enumerate(edges):
            if i == j:
                continue
            expected = partner if (i-j)%2 else (co,si)
            if e not in self.known:
                self.known[e] = expected
            else:
                cs,sn = self.known[e]
                cp,sp_ = expected
                # Two oriented unit vectors agree iff their determinant is zero
                # and their dot product is positive, including at angle pi.
                left = self.mul(sn,cp)
                right = self.mul(sp_,cs)
                c.positive(self.add(self.mul(cs,cp),self.mul(sn,sp_)))
                if left != right:
                    c.eq(left,right)
                    self.compatibility.append((v,left,right))


def alternatives(faces,stars,edges,cap,max_seed_pairs=40000):
    """Try every edge pair, using two deterministic growth tie orders."""
    verts = tuple(sorted(stars))
    lookup = {e:i for i,e in enumerate(edges)}
    masks = [sum(1<<lookup[tuple(sorted((v,a)))] for a,_,_ in stars[v]) for v in verts]
    alt = [alternating(faces,stars[v]) for v in verts]
    _,_,forced = restrictions(faces,stars)
    starts = islice(combinations(range(len(edges)),2),max_seed_pairs)
    pairs_considered = 0
    def walk(seed,reverse):
        deps = [1<<seed[0],1<<seed[1]]
        known = deps[0]|deps[1]
        steps = []
        done = set()
        lifts = 0
        closings = []
        while len(closings)<2:
            options = []
            for i,m in enumerate(masks):
                if i in done:
                    continue
                n = (m&~known).bit_count()
                if n>3 or (n==3 and lifts>=cap and not alt[i]):
                    continue
                dep = int(bool(m&deps[0])) + 2*int(bool(m&deps[1]))
                useful = (n<=2 and dep and (not closings or (closings[0][2]|dep)==3))
                # Transfer a proper contact without a radical, then prefer an
                # actual closing condition with unused seed dependence.
                cost = (0 if alt[i] and n==3 else 1 if useful and n==2 else
                        2 if useful else 3 if n<3 else 4, -i if reverse else i)
                options.append((cost,i,n,dep,useful))
            if not options:
                return None
            _,i,n,dep,useful = min(options)
            steps.append((verts[i],n))
            done.add(i)
            for j in range(2):
                if dep & (1<<j):deps[j] |= masks[i]&~known
            known |= masks[i]
            if n==3 and not alt[i]:
                lifts+=1
            if useful:
                closings.append((verts[i],lifts,dep))
        # All remaining folds should be finitely reconstructible wherever possible.
        rest=set(range(len(verts)))-done
        while rest:
            found = [i for i in rest if (masks[i]&~known).bit_count()<=3]
            if not found:break
            for i in found:known |= masks[i]
            rest.difference_update(found)
        complete = known.bit_count()==len(edges)
        score = (not complete,lifts,closings[0][1],-sum(edges[k] in forced for k in seed),len(steps))
        return score,steps,complete,tuple(c[0] for c in closings)
    ranked = {}
    for ij in starts:
        pairs_considered += 1
        for reverse in (False,True):
            w = walk(ij,reverse)
            if w is None:
                continue
            score,steps,continues,goals=w
            ranked[ij,tuple(steps)] = (score,ij,tuple(steps),continues,goals)
    return sorted(ranked.values()),forced,pairs_considered


def reconstruct(faces,stars,edges,seed,steps,goals):
    model=PairFolds(faces,seed)
    model.faces,model.stars=faces,stars
    model.processed=[]
    sets=[]
    for v,n in steps:
        prev=len(model.c.assertions)
        old=len(model.compatibility)
        if alternating(faces,stars[v]):
            model.contact(faces,v,stars[v])
            model.processed.append((v,4 if n==3 else n))
        else:
            model.vertex(faces,v,stars[v]);model.processed.append((v,n))
        if v in goals:
            tests = model.compatibility[old:]
            if not tests:
                tests=[(v,a,b) for op,a,b in model.c.assertions[prev:] if op=='=' and a!=b]
                tests.sort(key=lambda test:test[2]!=model.c.zero)
            sets.append(tests)
    return model,sets


def modulus(faces):
    from math import lcm
    m=lcm(4,*(2*len(f) for f in faces))
    p=1+m*((65521-1+m-1)//m)
    while not sp.isprime(p):p+=m
    return p


def gradients(model, candidates, p, seed_values):
    model.compatibility=candidates
    a,b=seed_values
    kw=dict(modulus=p*p)
    sizes=set(model.angles)
    h=fiber(model,sizes,(a,b),p,**kw)['residues']
    x=fiber(model,sizes,(a+p,b),p,**kw)['residues']
    y=fiber(model,sizes,(a,b+p),p,**kw)['residues']
    if any((z-w)%p for z,w in zip(x+y,h+h)):raise ArithmeticError('Invalid lifted norm derivative')
    return [(((sx-value)//p)%p,((sy-value)//p)%p) for value,sx,sy in zip(h,x,y)]


def compile_pair(cycles, *, max_lifts=12, witness_lifts=5, trials=18, witness=True, skip=(),max_seed_pairs=40000):
    """Return (model, metadata). Failure of a planning/witness budget never excludes a body."""
    start=monotonic()
    norm,labels=normalized(cycles)
    faces,stars,edges=topology(norm)
    ranked,forced,tried_pairs=alternatives(faces,stars,edges,max_lifts,max_seed_pairs)
    pair_total=len(edges)*(len(edges)-1)//2
    input_sha=hashlib.sha256(json.dumps(cycles,separators=(',',':')).encode()).hexdigest()
    skip={skip} if isinstance(skip,str) else set(skip)
    count=0
    fallback=None
    for index,(score,ij,steps,complete,goals) in enumerate(ranked):
        seed=[edges[i] for i in ij]
        if seed[1] in forced and seed[0] not in forced:seed.reverse()
        descriptor=json.dumps([input_sha,seed,steps,goals],separators=(',',':')).encode()
        plan_id=hashlib.sha256(descriptor).hexdigest()[:24]
        if plan_id in skip:
            continue
        model,sets=reconstruct(faces,stars,edges,seed,steps,goals)
        if len(sets)!=2 or not all(sets):continue
        count+=1
        tables=[s[:6] for s in sets]
        pair=tables[0][0],tables[1][0]
        outcome={'proved':False,'reason':'not tested' if not witness else 'no nonzero norm determinant within budget'}
        if witness and len(model.lift_inputs)<=witness_lifts:
            p=modulus(faces)
            for sample in [(2,3),(3,5)]:
                try:
                    deriv=gradients(model,tables[0]+tables[1],p,sample)
                except (ZeroDivisionError,ValueError):
                    continue
                choices=[(i,j,ld[0]*rd[1]-ld[1]*rd[0])
                         for i,ld in enumerate(deriv[:len(tables[0])])
                         for j,rd in enumerate(deriv[len(tables[0]):])]
                good=next(((i,j,d%p) for i,j,d in choices if d%p),None)
                if good:
                    i,j,d=good
                    pair=tables[0][i],tables[1][j]
                    outcome=dict(proved=True,prime=p,seed_values=sample,norm_jacobian_mod_prime=d)
                    break
        model.compatibility=list(pair)
        meta=dict(applicable=True,faces_sha256=input_sha,plan_id=plan_id,plan_index=index,
                  labels=labels,seed_edges=seed,positive_seeds=all(e in forced for e in seed),
                  seed_forced_convex=[e in forced for e in seed],face_sizes=sorted(model.angles),
                  steps=steps,closures=[c[0] for c in pair],height_count=len(model.lift_inputs),
                  sheet_count=2**len(model.lift_inputs),can_propagate_all_folds=complete,
                  plan_score=score,seed_pairs_considered=tried_pairs,seed_pairs_total=pair_total,candidate_walks=len(ranked),
                  algebraic_independence=outcome,ranked_candidates_compiled=count)
        if fallback is None:fallback=(model,meta)
        if outcome['proved'] or not witness or count>=trials:
            break
    if fallback is None:
        return None,dict(applicable=False,reason='no unskipped two-closure walk within lift/order budget',
                         seed_pairs_considered=tried_pairs,seed_pairs_total=pair_total,candidate_walks=len(ranked),labels=labels,
                         faces_sha256=input_sha,seconds=monotonic()-start)
    if not outcome['proved']:model,meta=fallback
    meta['ranked_candidates_compiled']=count
    meta['seconds']=monotonic()-start
    return model,meta


def export(model,meta):
    """Remove dead gates and express seed trigonometry in compact coordinate primitives."""
    c=model.c
    trig={}
    for j,e in enumerate(model.seed):
        raw=c.ids[('var',f'seed{j}')]
        square=c.calc('*',raw,raw)
        den=c.calc('+',c.one,square)
        co=c.calc('/',c.calc('-',c.one,square),den)
        si=c.calc('/',c.calc('*',c.two,raw),den)
        trig[co]=('seedcos',j);trig[si]=('seedsin',j)
    rad={}
    heights={r['name'] for r in model.lift_inputs}
    for op,a,b in c.assertions:
        row=c.nodes[a]
        if op=='=' and row[0]=='*' and row[1]==row[2]:
            var=c.nodes[row[1]]
            if var[0]=='var' and var[1] in heights:rad[row[1]]=b
    needed={}
    nodes=[]
    def translate(k):
        if k in needed:return needed[k]
        op,*args=c.nodes[k]
        if k in trig:rec=trig[k]
        elif op in ('int','var'):rec=(op,*args)
        else:rec=(op,translate(args[0]),translate(args[1]))
        i=len(nodes);nodes.append(rec);needed[k]=i
        return i
    residuals=[[translate(a),translate(b)] for _,a,b in model.compatibility]
    lift_inputs=[dict(r,node=translate(c.ids['var',r['name']]),radicand=translate(rad[c.ids['var',r['name']]]))
                 for r in model.lift_inputs]
    known=[[a,b,translate(co),translate(si)] for (a,b),(co,si) in sorted(model.known.items())]
    positive=[translate(a) for op,a,b in c.assertions if op=='>' and b==c.zero]
    extra=[[translate(a),translate(b)] for op,a,b in c.assertions if op=='='
           and (a,b) not in [(x,y) for _,x,y in model.compatibility] and
           not any(c.nodes[a]==('*',k,k) and y==b for k,y in rad.items())]
    _,_,forced=restrictions(model.faces,model.stars)
    forbidden=forbidden_pairs(model.faces,model.stars)
    return dict(meta,nodes=nodes,lift_inputs=lift_inputs,residuals=residuals,known_folds=known,
                corner_constants=model.corner_constants,
                positive_nodes=positive,additional_equalities=extra,forced_convex_edges=sorted(forced),
                forbidden_reflex_pairs=sorted(forbidden),schema='fold-pair-v1',
                reconstruction_scope='necessary for exposed proper regular-panel bodies')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--case');group.add_argument('--input',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--max-lifts',type=int,default=12)
    parser.add_argument('--witness-lifts',type=int,default=5)
    parser.add_argument('--trials',type=int,default=18)
    parser.add_argument('--max-seed-pairs',type=int,default=40000)
    parser.add_argument('--no-witness',action='store_true')
    parser.add_argument('--skip',action='append',default=[],help='exclude this previously tried plan ID (repeatable)')
    args=parser.parse_args()
    if args.input:data=json.loads(args.input.read_text())
    else:
        index=int(args.case.upper().removeprefix('C'))-1
        lines=(OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl').read_text().splitlines()
        if index<0 or index>=len(lines):parser.error('Invalid census case')
        data=json.loads(lines[index])
    model,meta=compile_pair(data['faces'],max_lifts=args.max_lifts,witness_lifts=args.witness_lifts,
                            witness=not args.no_witness,trials=args.trials,skip=args.skip,
                            max_seed_pairs=args.max_seed_pairs)
    result=export(model,meta) if model else meta
    args.out.parent.mkdir(exist_ok=True,parents=True)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(meta))


if __name__=='__main__':main()

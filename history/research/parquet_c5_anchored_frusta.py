"""Add pentagonal frusta to C5 faces. The seam tests depend only on exact folds.

All five Z panels below a large rim have equal legs: every panel is isosceles
and consecutive panels share one leg. The five elevations coincide, so the
upper rim is a horizontal equiangular pentagon. The lateral halfspaces cut
precisely the solid frustum out of the slab between the two pentagon planes.
All other vertices therefore lie on or above the upper plane. Cutting off this
cap gives a parent with a C5 marking, unless only its large lid remains. Each Z
panel has exactly one short edge, so different short pentagons share no panels.
Removing all their caps commutes. A double frustum loses its whole volume in
this simultaneous removal, and is treated separately. Any other resulting
parent has positive volume: after a first removal any surviving cap keeps
its small pentagon; at the final removal the exceptional lid can only have
come from one already removed cap. A newly inserted pentagon cannot expose a
new small-pentagon cap. An adjacent pre-existing face acquires a C5 neighbor,
and stacking along a small pentagon would make paired Z faces coplanar.

For the reverse construction take each convex parent's marked face and make
a positive inner parallel offset, with the prescribed slope and sufficiently
small height. Equiangularity gives the same base angles on all five Z panels.
Along every original edge the rotation of each selected incident normal
towards its neighboring normal is phi. Strict order in the edge's normal
cone is exactly theta + count*phi < pi. In the spherical normal polygon of
an old vertex, the chosen incident normal is cut off along the two adjacent
sides by these two new normals. The seam inequalities keep all marked points
on the original edges in cyclic order. The convex polygon cut out by their
successive great-circle chords is its new normal cone. A positive area at
each remaining vertex is required; intrinsic curvature loses 12 degrees
per cap incident there. For sufficiently small individual cap heights, the
inner parallel pentagons have positive edges, and every nonincident face
retains its strict facet halfspace inequalities. Thus the caps can be
attached simultaneously at exactly the allowed sets, for every original
choice of the face shapes. Reflections are included by the unmarked map code.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations
from flint import ctx
from parquet_c5_anchored import OUT,ROOT,N,SEED,hinges as anchored,load,save,code
from parquet_c5_quad_growth import FOLDS,BASE
from parquet_c10_witnesses import physical_fans
from parquet_layer_links import fold_cosine
from parquet_mixed_chains import REAL,tri_cos
from parquet_sixty_q27_exact_read import read_exact
from parquet_trivalent_survey import move_pattern
from parquet_gj_angle_checks import angle
from fractions import Fraction

@cache
def four_table():
    rows=load(BASE)['rows']; ft=load(FOLDS);g={}
    for sk,ds in ft.items():
        r=tuple(map(tuple,rows[int(sk)-1]['ring']))
        es=list(map(read_exact,ds))
        for k in range(5):
            for d in (-1,1):
                q=move_pattern(r,k,d)
                v=tuple(es[(k+i)%5 if d==1 else (k-i-1)%5] for i in range(5))
                assert q not in g or v==g[q]
                g[q]=v
    return g

@cache
def signs(r):
    # New frustum touches its large base at acute 60-degree corners.
    # phi is its uniform seam angle. One chosen side costs phi, two cost 2 phi.
    if any(len(v)==4 for v in r):return None
    if all(len(v)==3 for v in r):q=four_table()[r]
    else:q=tuple(map(fold_cosine,anchored(r)))
    c=tri_cos(5,3,3,True)
    return tuple((REAL.gt(x,-c),REAL.gt(x,1-2*c*c)) for x in q)

def options(faces):
    marks=list(physical_fans(faces,SEED))
    if any(r==((6,6),)*5 for j,r in marks):return None
    possible={};restricted=set()
    stars=defaultdict(list);shared=defaultdict(list)
    for i,(vs,ws) in enumerate(faces):
        for j,(v,a) in enumerate(zip(vs,ws)):
            stars[v].append(a)
    for i,r in marks:
        s=signs(r)
        if s is None or not all(x for x,y in s):continue
        # Old pentagon contributes 108 deg, its two new 60s contribute 120.
        if any(sum(map(angle,stars[v]))+Fraction(1,15)>=2 for v in faces[i][0]):continue
        possible[i]=r
        vs=faces[i][0]
        for j,v in enumerate(vs):
            e=frozenset((v,vs[(j+1)%5]))
            shared[e].append(i)
            if not s[j][1]:restricted.add(e)
    forbidden=[set(shared[e]) for e in restricted if len(shared[e])==2]
    budgets={v:sum(map(angle,ls)) for v,ls in stars.items()}
    # Some pentagons contact only at a vertex: the defect test includes them.
    return [sel for k in range(len(possible)+1) for sel in combinations(possible,k)
            if not any(a.issubset(sel) for a in forbidden)
            and all(budgets[v]+Fraction(n,15)<2 for v,n in Counter(v for j in sel for v in faces[j][0]).items())]

def attach(faces,selected):
    next_v=max(max(r) for r,_ in faces)+1
    fs=[]
    for i,(r,w) in enumerate(faces):
        if i not in selected:fs.append((r,w));continue
        assert tuple(w)==SEED
        s=tuple(range(next_v,next_v+5));next_v+=5
        for j,a in enumerate(r):
            k=(j+1)%5
            fs.append(((a,r[k],s[k],s[j]),(3,3,6,6)))
        fs.append((s,SEED))
    return fs

def library():
    rows=load(OUT/'parquet-c5-witnesses.json.gz')['models']
    rows.update(load(OUT/'parquet-c5-core-models.json.gz'))
    for name in ('parquet-c5-quad-caps','parquet-c5-quad-closures','parquet-c5-conditional','parquet-c5-reconciliation'):
        f=OUT/(name+'.json.gz')
        if f.exists():
            obj=load(f)
            rows.update({k:v for k,v in obj.get('models',{}).items() if v.get('status')!='infeasible'})
    for directory in (ROOT,OUT.parent/'tmp'/'parquet-c5-quad'):
        for f in directory.glob('*.*.0.json.gz'):
            rows.update({k:v for k,v in load(f).get('models',{}).items() if v.get('status')=='realized'})
    return {k:v['faces'] for k,v in rows.items()}

def run():
    rows=library()
    result={};counts=Counter();large=[]
    for key,fs in rows.items():
        sets=options(fs)
        if sets is None:counts['already frustum']+=1;continue
        counts['nucleus']+=1
        if len(sets)<=1:continue
        counts['expandable nuclei']+=1
        ss={}
        for sel in sets:
            if not sel:continue
            faces=attach(fs,sel);m=code(faces)
            if m not in ss:ss[m]=dict(parent=key,sites=sel,faces=faces)
        assert result.keys().isdisjoint(ss)
        result.update(ss);counts['expanded']+=len(ss)
    standalone=[(tuple(range(5)),SEED),(tuple(range(5,10)),SEED),
        *(( (j,(j+1)%5,(j+1)%5+5,j+5),(3,3,6,6)) for j in range(5))]
    result[code(standalone)]=dict(parent=None,sites=None,faces=standalone)
    double=attach(standalone,(0,))
    result[code(double)]=dict(parent=None,sites=None,faces=double)
    counts['initial parents']=len(rows);counts['outside library']=len(set(result)-rows.keys())
    save(OUT/'parquet-c5-anchored-frusta.json.gz',dict(counts=counts,models=result))
    print(counts,flush=True)
if __name__=='__main__':
    with ctx.workprec(192):run()

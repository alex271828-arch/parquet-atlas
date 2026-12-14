"""Generate the octagon-bearing cube decorations and their disjoint center replacements.

The shell is an exact integer halfspace intersection. An additive square
cupola is given exact points over Q(sqrt(2)) on any square-symmetric rim.
Both canonical incidences and strict supports are tested after all changes.
"""
from collections import Counter
from itertools import combinations,product
from flint import ctx
import numpy as np
from parquet_c8_archive import ALLOWED,BASE,code,marks,nonfamily,trees,save,OUT
from parquet_decagon_333_closures import verified_code
from parquet_f_cap_witnesses import add,sub,scale,cross,dot
from parquet_mixed_chains import REAL
from parquet_pass_b_empty_octagons import PANELS,EDGES,facet_ring,cube_shell
from parquet_rim10_family_geometry import angles_for
from parquet_rim10_known_maps import sides,edge
from parquet_sixty_ncap_witnesses import platonic
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_z_skew_recipes import census,bits
from parquet_z_trivalent_totals import read

TRI=(3,)*3
RECT=(4,)*4

def unit(v):return scale(v,1/dot(v,v).sqrt())

def cap(points,shell,rim,parity,normal,cut):
    rim=rim[parity:]+rim[:parity]
    ds=[sub(points[b],points[a]) for a,b in sides(rim)]
    # All four flanks may collapse together to a rectangular crown.
    length2=dot(ds[0],ds[0]);assert all(dot(d,d)==length2 for d in ds[::2])
    height=(length2/2).sqrt()/(2 if cut else 1)
    normals=[cross(normal,unit(d)) for d in ds]
    assert REAL.cmp(dot(cross(ds[0],ds[1]),normal),0)>0
    ids=[]
    top=[]
    for i,v in enumerate(rim):
        # In-plane displacement has norm h and is normal to its rectangle.
        p=add(points[v],scale(add(normal,normals[i if i%2 else i-1]),height))
        if p not in ids:ids.append(p)
        top.append(len(points)+ids.index(p))
    points.extend(ids)
    assert len(ids)==(8 if cut else 4)
    for i,(a,b) in enumerate(sides(rim)):
        j=(i+1)%8
        vertices=tuple(dict.fromkeys([a,b,top[j],top[i]]))
        w=RECT if i%2 else ((3,3,6,6) if cut else TRI)
        assert len(vertices)==len(w);shell.append((vertices,w))
    crown=tuple(dict.fromkeys(top));shell.append((crown,BASE if cut else RECT))

def construct(host,block,bevel,centers,phases):
    old=list(product((-1,1),repeat=3)); assert platonic(8)[0]==old
    facenormals=[tuple((sum(old[v][j] for v in f)//4) for j in range(3)) for f in host['host_faces']]
    edgecenters=[tuple((u+v)//2 for u,v in zip(old[a],old[b])) for a,b in host['host_edges']]
    deepmask=sum(1<<PANELS.index(facenormals[f]) for f in block['collapsed'])
    edgemask=sum(1<<EDGES.index(edgecenters[i]) for i in bits(bevel))
    orig,pts=cube_shell(deepmask,edgemask)
    geometry=[tuple(REAL(int(t)) for t in p) for p in pts]
    operations=[]
    skip=set()
    for p,is_cut in [(j,False) for j in block['whole_cupolas']]+[(j,True) for j in block['cut_cupolas']]:
        n=facenormals[p];i=PANELS.index(n);r,w=orig[i];assert w==BASE
        parity=int(np.count_nonzero(pts[r[0]]!=pts[r[1]])!=1)
        operations.append((r,parity,tuple(map(REAL,n)),is_cut));skip.add(i)
    for p,phase in zip(centers,phases,strict=True):
        n=facenormals[p];face=PANELS.index(n);top=set(orig[face][0]);assert orig[face][1]==RECT
        disk={i for i,(r,_) in enumerate(orig) if top.intersection(r)}
        assert Counter(orig[i][1] for i in disk)=={TRI:4,RECT:5}
        assert skip.isdisjoint(disk);skip.update(disk)
        perimeter={}
        for i in disk-{face}:
            r,w=orig[i]
            e,=[edge(a,b) for a,b in sides(r) if a not in top and b not in top]
            perimeter[e]=w
        outer=sorted({v for ed in perimeter for v in ed})
        assert len(outer)==8 and len({int(pts[v]@n) for v in outer})==1
        rim=facet_ring(pts,np.array(outer),np.array(n));assert all(edge(a,b) in perimeter for a,b in sides(rim))
        if phase:
            parity=int(perimeter[edge(*rim[:2])]!=RECT)
            operations.append((rim,parity,tuple(map(REAL,n)),phase==2))
        else:
            operations.append((rim,None,None,None))
    shell=[f for i,f in enumerate(orig) if i not in skip]
    for rim,parity,n,is_cut in operations:
        if parity is None:shell.append((rim,BASE))
        else:cap(geometry,shell,rim,parity,n,is_cut)
    rem=sorted({v for r,_ in shell for v in r});ren=dict(zip(rem,range(len(rem))))
    faces=[(tuple(ren[v] for v in r),w) for r,w in shell]
    return [geometry[v] for v in rem],faces

def run():
    target=read('parquet-c8-archive.json.gz')['inverses'];by_class={};models={}
    for has_z in (True,False):
        g=census(8,trivalent_mark=has_z)
        for block in g['blocks']:
            deep=set(block['collapsed'])
            eligible=sorted(i for i in deep if all(set(g['host_faces'][i]).isdisjoint(f) or j in deep for j,f in enumerate(g['host_faces'])))
            for b in block['bevel_masks']:
                for n in range(len(eligible)+1):
                    for centers in combinations(eligible,n):
                        if any(set(g['host_faces'][i])&set(g['host_faces'][j]) for i,j in combinations(centers,2)):continue
                        for phases in product(range(3),repeat=n):
                            coords,fs=construct(g,block,b,centers,phases)
                            assert all(w in ALLOWED for _,w in fs)
                            if not nonfamily(fs):continue
                            key=code(fs)
                            assert key==fingerprint(verified_code(coords,fs,angles_for(fs)))
                            recipe=dict(collapsed=sorted(deep),beveled=list(bits(b)),whole=block['whole_cupolas'],cut=block['cut_cupolas'],centers=centers,phases=phases)
                            models.setdefault(key,dict(faces=fs,recipe=recipe,belts=trees(fs)))
                            by_class.setdefault(n,set()).add(key)
    assert target.keys()<=models.keys(),(target.keys()-models.keys())
    return dict(host_faces=g['host_faces'],host_edges=g['host_edges'],host_vertices=list(product((-1,1),repeat=3)),models=models,
                independently_verified_inverse_keys=sorted(target),by_center_count={k:sorted(v) for k,v in by_class.items()})
if __name__=='__main__':
    with ctx.workprec(192):d=run()
    save(OUT/'parquet-c8-archive-cube.json.gz',d)
    print('cube constructions',len(d['models']),'at center counts',{k:len(v) for k,v in d['by_center_count'].items()},'verified four inverses')

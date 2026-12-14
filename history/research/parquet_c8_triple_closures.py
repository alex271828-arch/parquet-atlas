"""Close the symmetric octagonal three-triangle fold and classify its root table."""
from collections import Counter
from functools import partial
import argparse
from flint import ctx, fmpz_poly
from parquet_c8_triple import (N, Q, BASE, T, Z, WORDS, ball, c, s, REAL, first_disk,
    encode, pivot, IntervalSurface, fold_id, _frames, traverse, certify_realization,
    boundary_transfer, save, code, OUT)
from parquet_z_3344_paired_anchors import load

def symmetric_fold():
    return -s(16)/((1-c(16))*REAL(3).sqrt())

def categories():
    rows=load(OUT/'parquet-c8-triple-folds.json')['local']
    results=[]
    for row in rows:
        far=[set(map(tuple,a)) for a in row['far']]
        pairs=[(a,tuple(p),b,tuple(q)) for a,p,b,q in row['pairs']]
        if any(far):
            assert not pairs and sum(map(bool,far))==1
            only=next(a for a in far if a)
            if only=={('T',3,6,5),('T',6,3,5)}:
                why='four panels can cover at most four of the eight necessary far sixes'
            else:
                assert only=={('T',3,6,4),('T',6,3,4),('Z',6,3,5)}
                why='every panel on one parity must be Z with a trivalent upper corner and all degrees at most four'
        else:
            menus=[{(a,p) for a,p,_,_ in pairs},{(b,q) for _,_,b,q in pairs}]
            if any(all(a=='T3' and (a,p[::-1]) not in side for a,p in side) for side in menus):
                why='a forced triangular apex cannot reverse'
            elif all(a==b and p==q for a,p,b,q in pairs):
                x=symmetric_fold()
                assert x==boundary_transfer(N,Q,x)
                u=(1-c(N))/2-s(N)*s(3)*x
                poly=fmpz_poly(row['poly'])
                y=REAL(0)
                for cf in reversed(poly.coeffs()):y=y*u+int(cf)
                assert y==0 and abs(float(ball(u))-row['u'])<1e-12
                why='symmetric; common side-panel kind and triangular corner panels'
            else:
                assert any(side=={('Z',(5,3))} for side in menus)
                assert any(side=={('T3',(3,3)),('Z',(4,3))} for side in menus)
                why='alternating high Z and low T/Z; separate upper-rim test'
        results.append(dict(u=row['u'],reason=why))
    return results

def search(letter):
    x=symmetric_fold()
    fr=_frames((Q,)*N,(fold_id(x),)*N,BASE)
    panel={'T':T,'Z':Z}[letter]
    root=encode(first_disk(dict(edge_words=(panel,)*N,corner_words=(T,)*N),fr,BASE))
    if letter=='Z':
        from parquet_layer_links import cross,dot
        from parquet_rim10_search_links import vector
        from parquet_c16_trivalent import trivalent_checks
        skin=IntervalSurface(root)
        follow={a:b for a,b in skin.starts}
        assert len(follow)==len(skin.starts)==16
        a=first=next(iter(follow))
        directions=[]
        while not directions or a!=first:
            b=follow[a]
            directions.append(vector(skin.halfedges[a,b][1]))
            assert directions[-1][2]==0 and set(skin.starts[a,b].labels)=={3,6}
            a=b
        assert len(directions)==16
        turns=[cross(a,b)[2] for a,b in zip(directions[-1:]+directions,directions)]
        assert all(q==turns[0] for q in turns) and abs(turns[0])==s(16)
        assert all(dot(a,b)==-c(16) for a,b in zip(directions[-1:]+directions,directions))
        # Every positive circuit with these ordered directions bounds a convex
        # equiangular section. Each rim edge lies on one of the supporting walls.
        # Its opposite cap has a single 16-gon or only (3,5) exterior fans:
        # 157.5 < exterior sum < 180. A cut along the section turns such a
        # cap into a PP on the alphabet of pass 16, whose (3,5) belt is excluded.
        cap=trivalent_checks()
        return dict(section=16,upper_fans=[[3,5]],pass16_checks=cap['strict_comparisons'],
                    models={},infeasible={})
    rule=partial(pivot,words=WORDS)
    fwd,log=traverse(root,False,IntervalSurface,pivot_rule=rule)
    rev,check=traverse(root,True,IntervalSurface,pivot_rule=rule)
    assert fwd.keys()==rev.keys()
    models={};rejected={}
    for k,fs in fwd.items():
        faces=[(f.ring,f.word) for f in fs]
        assert k==code(faces)
        witness=certify_realization(fs)
        if witness['status']=='infeasible':
            rejected[k]=witness
        elif witness['status']=='realized':
            models[k]=dict(faces=faces,vertices=witness['vertices'])
        else:raise ArithmeticError(witness)
    return dict(forward=log,reverse=check,models=models,infeasible=rejected)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('table','T','Z'))
    stage=ap.parse_args().stage
    with ctx.workprec(224):
        if stage=='table':
            out=categories()
            print(Counter(r['reason'] for r in out))
        else:
            out=search(stage)
            print(stage,out.get('forward',out.get('section')),len(out['models']),len(out['infeasible']),flush=True)
    save(OUT/f'parquet-c8-triple-{stage}.json.gz',out)

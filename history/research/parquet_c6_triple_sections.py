"""Planar section and cap restrictions at every symmetric all-333 hexagon layer."""
from itertools import product,combinations_with_replacement
from flint import ctx
from parquet_c6_triple import LABELS,start,symmetric
from parquet_c8_triple import Q,c,s,REAL,IntervalSurface
from parquet_c16_direct_caps import bracelets
from parquet_c12_trivalent import trivalent_checks
from parquet_gj_angle_checks import angle,fold_cosine
from parquet_layer_links import cross,dot
from parquet_rim10_search_links import vector
from parquet_z_3344_paired_anchors import save,load
from parquet_z_trivalent_totals import OUT

def sections():
    fans={k:[p for p in combinations_with_replacement(LABELS,2)
             if angle(k)<sum(map(angle,p))<1] for k in (6,12)}
    assert fans=={6:[(3,4),(3,5)],12:[(3,5)]}
    hinges={}
    for k,pairs in fans.items():
        for p in pairs:
            for a,b in (p,p[::-1]):hinges[k,a,b]=fold_cosine(k,a,b)
    collisions=[(a,b) for a in hinges for b in hinges if a[0]!=b[0] and a[1]==b[1]
                and hinges[a]==hinges[b]]
    assert not collisions
    ref=trivalent_checks()
    assert [3,5] in ref['exclusions']
    out=[]
    for letters in bracelets(6):
        word=''.join(letters)
        surf=IntervalSurface(start(word))
        follow={a:b for a,b in surf.starts}
        init=a=next(iter(follow));directions=[]
        while not directions or a!=init:
            b=follow[a]
            dirs=vector(surf.halfedges[a,b][1])
            assert dirs[2]==0 and sum(map(angle,surf.starts[a,b].labels))==1
            directions.append(dirs);a=b
        assert len(directions)==len(surf.starts)==6+word.count('Z')
        seq=[];turn_signs=[]
        for v,w in zip(directions[-1:]+directions,directions):
            k,=(k for k in (6,12) if dot(v,w)==-c(k))
            seq.append(k);turn_signs.append(REAL.cmp(cross(v,w)[2],0))
        assert len(set(turn_signs))==1 and sum(1-angle(k) for k in seq)==2
        assert seq.count(12)==2*word.count('Z') and seq.count(6)==word.count('T')
        if set(seq)=={6}:case='equiangular hexagonal section, direct closure search'
        elif set(seq)=={12}:case='C12 section: pass 12 excludes the only proper cap (3,5)'
        else:case='neighboring section angles demand distinct hinge cosines'
        out.append(dict(panels=word,rim=seq,verdict=case))
    assert len(out)==13
    return out

if __name__=='__main__':
    with ctx.workprec(224):r=sections()
    save(OUT/'parquet-c6-triple-sections.json',r)
    print(len(r),'bracelets checked')

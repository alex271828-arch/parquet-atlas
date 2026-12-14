"""Exact closed witnesses for the two- and four-K prism constructions."""
from collections import Counter
from hashlib import sha256
from itertools import product

from flint import ctx
from parquet_f_cap_witnesses import capped_prism, canonical_map, trig_tables, verify_geometry
from parquet_k_rim import CAT, K


def ends(width,height):
    limit=min(width,height)
    collapse='point' if width==height else ('width closes' if width<height else 'height closes')
    return (('flat',0),('frustum',1),(collapse,limit))


def model(trig,s,w,h,H,left,right):
    """Opposite caps with decreases left and right. H=h is the straight prism."""
    one,zero=trig[0]
    r=s-w
    a=2*one
    roof=a+r*trig[20][1]
    base=[(r*one/2,roof),((s+w)*one/2,roof),(s*one,a),
          (s*one,zero),(zero,zero),(zero,a)]
    caps={0:(w,left)} if left else {}
    if H==h:
        if right:
            caps[3]=s,right
        return capped_prism(base,K,h,caps,trig)

    xyz,facets=capped_prism(base,K,h,caps,trig)
    # Extend the two side walls as single K facets into a second band.
    strip=h-H
    depth=strip*trig[20][1]
    rise=strip*one/2
    lower=[len(xyz),len(xyz)+1]
    upper=[i+2 for i in lower]
    for z in (rise,h*one-rise):
        xyz.extend(((s*one,-depth,z),(zero,-depth,z)))
    facets=[(vs,ws) for vs,ws in facets if set(vs) not in
            ({2,3,8,9},{3,4,9,10},{4,5,10,11})]
    for j,(shoulder,floor) in enumerate(((2,3),(5,4))):
        facets.append(([shoulder,floor,lower[j],upper[j],floor+6,shoulder+6],
                       (4,12,6,6,12,4)))
    facets.extend([([3,4,*reversed(lower)],(4,)*4),([9,10,*reversed(upper)],(4,)*4)])
    if not right:
        return xyz,facets+[([*lower,*reversed(upper)],(4,)*4)]
    tipxyz,tipfaces=capped_prism(base,K,H,{3:(s,right)},trig)
    idx=dict(zip((3,4,9,10),lower+upper))
    for i,(x,y,z) in enumerate(tipxyz[12:],12):
        idx[i]=len(xyz)
        xyz.append((x,y-depth,z+rise))
    facets.extend(([idx[i] for i in vs],labels) for vs,labels in tipfaces if max(vs)>=12)
    return xyz,facets


def witnesses():
    exact,balls=trig_tables()
    examples={}
    # Four quantities w<s and H<=h. Their weak order determines which
    # ends may collapse. All weak orders have representatives in this grid.
    grid=(2,4,6,8)
    for s,w,h,H in product(grid,repeat=4):
        if w>=s or H>h:
            continue
        for (lc,l),(rc,r) in product(ends(w,h),ends(s,H)):
            key=(2 if H==h else 4,lc,rc)
            if key not in examples:
                examples[key]=s,w,h,H,l,r
    codes={}
    for (count,lc,rc),params in examples.items():
        obj=model(exact,*params)
        code=canonical_map(obj[1])
        if code in codes:
            codes[code]['other_markings'].append((lc,rc))
            continue
        verify_geometry(obj,model(balls,*params),exact)
        xyz,facets=obj
        assert all(word in CAT.corner_words(word[0]) for _,word in facets)
        assert sum(len(v) for v,_ in facets)//2 == len(xyz)+len(facets)-2
        codes[code]={'K_faces':count,'crown':lc,'floor':rc,'other_markings':[],
                     'dimensions_s_w_h_H_and_decreases':params,
                     'unmarked_map_sha256':sha256(repr(code).encode()).hexdigest(),
                     'V':len(xyz),'E':len(xyz)+len(facets)-2,'F':len(facets),
                     'facets':[{'vertices':vs,'angles':word} for vs,word in facets]}
    assert Counter(row['K_faces'] for row in codes.values())=={2:21,4:12}
    return list(codes.values())


if __name__=='__main__':
    import json
    ctx.prec=192
    print(json.dumps(witnesses(),indent=2))

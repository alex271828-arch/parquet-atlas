"""Geometrically certify closed witnesses for every five-block C10 belt on {5,3}.

For each of six nonconstant bracelets, reconstruct the convex hull from stored
exact coordinates. Compute its rooted ring from the face incidences. Its type
and its belt can consequently be checked independently of the originating pass.
"""
from collections import defaultdict
from functools import cache

from flint import ctx

from parquet_c10_collar import LABELS, pyramid_cap
from parquet_c20_collar import code
from parquet_f_cap_witnesses import verify_geometry
from parquet_rim10_family_geometry import angles_for, enclose
from parquet_sixty_q27_exact_read import read_exact
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT, read


# Coordinates are indexed by the unmarked incidence/angle map.
DIRECT = 'parquet-z-4433-direct.json.gz'
MODELS = {
    74: (DIRECT,'c3bd47ef269f0cc86c8d95208674bcde8b99fc4f8e82aeb83644f354b8e0c5d3',3),
    75: (DIRECT,'817148b0d333e10cf2779ee5a7bc36a7e9c9ca29456f7fd85deca7768baf4a14',3),
    76: ('parquet-z-single-quad-belt4-direct.json.gz','8a7f63c81a20c115b5f7bc96b5fcd300d84f4561c02fe1fed923abb219c08187',2),
    77: (DIRECT,'0a79c9c694a85669204caaf8e0fb1329056054aed5c707bd327b71419705c49f',3),
    78: (DIRECT,'5c5254ba4c8522863ac97042fec60050e82b13e907827ada091ee73f7c61312c',3),
    79: ('parquet-z-3344-direct.json.gz','78cf31cd7c0cdf3b5f273d022b0212aa1950592c6c79d0d598cd5e1e69574d70',1),
}


@cache
def canonical(belt):
    return min(move_pattern(belt,i,d) for i in range(10) for d in (-1,1))


def marked_belt(faces,mark):
    ring,word = faces[mark]
    assert tuple(word)==(10,)*10
    around = defaultdict(list)
    for f,(r,w) in enumerate(faces):
        for j,(v,a) in enumerate(zip(r,w,strict=True)):
            around[v].append((r[j-1],r[(j+1)%len(r)],a,f))
    belt = []
    for j,v in enumerate(ring):
        ray = ring[j-1]
        stop = ring[(j+1)%10]
        seen = {mark}
        fan = []
        while ray!=stop:
            (lo,hi,a,f), = [p for p in around[v] if p[3] not in seen and ray in p[:2]]
            ray = hi if ray==lo else lo
            seen.add(f)
            fan.append(a)
        assert len(seen)==len(around[v])
        belt.append(tuple(fan))
    return canonical(tuple(belt))


def compact_witness(model,mark):
    faces = [(tuple(r),tuple(w)) for r,w in model['faces']]
    old = {v['id']:tuple(read_exact(x) for x in v['xyz']) for v in model['vertices']}
    order = {v:i for i,v in enumerate(sorted(old))}
    dense = [(tuple(order[v] for v in r),w) for r,w in faces]
    points = [old[v] for v in sorted(old)]
    verify_geometry((points,dense),(enclose(points),dense),angles_for(dense))
    allowed = {(n,)*n for n in LABELS}
    for word in ((3,3,6,6),(3,6,3,6)):
        allowed.update(word[i:]+word[:i] for i in range(4))
    assert all(w in allowed for r,w in faces)
    # A standard type containing C10 can have an additional C5 only in the
    # singly clipped pentagonal antiprism, with no vertices of degree >=4
    # away from its pentagon, and with just 12 facets in total.
    assert any(w==(5,)*5 for r,w in faces) and len(faces)>12
    return dict(type=code(faces),mark=mark,sectors=marked_belt(faces,mark),
                faces=faces,vertices=model['vertices'],
                support_comparisons=sum(len(points)-len(r) for r,_ in faces),
                corner_angles=sum(len(r) for r,_ in faces))


def check():
    angular = {b['id']:canonical(tuple(map(tuple,b['sectors']))) for b in
               read('parquet-c10-belts.json')['belts'] if b['family']=='5,3 blocks'}
    out={}
    for i,(source,key,mark) in MODELS.items():
        row=read(source)
        tab=row['types'] if 'types' in row else row['models']
        data=compact_witness(tab[key],mark)
        assert data['type']==key and data['sectors']==angular[i]
        out[i]=data
    # At the uniform (3,5) end use the regular pentagonal rotunda.
    from parquet_sixty_q27_three_triangle_regular_cores import references
    _,_,facets,_=next(r for r in references() if r[0]=='J6')
    rotunda=code([(r,(len(r),)*len(r)) for r in facets])
    row,= [r for r in read('parquet-c20-direct-caps.json')['rows']
           if r['pair']==[3,5] and r['first_layer']=='TTTTT']
    model,= [v for v in row['realized'].values() if code(v['faces'])==rotunda]
    mark,= [j for j,(r,w) in enumerate(model['faces']) if len(r)==10]
    out[73]=compact_witness(model,mark)
    assert out[73]['sectors']==angular[73]
    pyramid=pyramid_cap()
    mark,= [j for j,(r,w) in enumerate(pyramid['faces']) if w==(10,)*10]
    belt=marked_belt(pyramid['faces'],mark)
    assert belt==angular[80]
    out[80]=dict(**pyramid,mark=mark,sectors=belt)
    assert out.keys()==angular.keys() and len({d['type'] for d in out.values()})==len(out)
    return dict(seed=10,models=dict(sorted(out.items())),closing_belts=sorted(out))


if __name__=='__main__':
    with ctx.workprec(192):
        result=check()
    save(OUT/'parquet-c10-five-blocks.json',result)
    print(result['closing_belts'])

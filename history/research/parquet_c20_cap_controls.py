"""Read all 4433 auxiliary skirts and replace their closed decagon by the C20 collar."""
from collections import Counter, defaultdict
from flint import ctx

from parquet_c20_collar import code, cut_antiprism, edges, verify_geometry
from parquet_gj_angle_checks import fold_cosine
from parquet_mixed_chains import REAL
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT, read


def candidates(faces):
    incidence = defaultdict(list)
    for i, (ring, _) in enumerate(faces):
        for v in ring:
            incidence[v].append(i)
    for base_id, (base, word) in enumerate(faces):
        if word != (10,)*10 or any(len(incidence[v]) != 3 for v in base):
            continue
        incoming = {}
        outgoing = {}
        skirt = []
        labels = []
        for a, b in edges(base):
            side, = (set(incidence[a]) & set(incidence[b])) - {base_id}
            ring, w = faces[side]
            if sorted(w) != [3,3,6,6] or w[ring.index(a)] != w[ring.index(b)]:
                break
            j = ring.index(a)
            sense = 1 if ring[(j+1)%4] == b else -1
            assert ring[(j+sense)%4] == b
            outgoing[a] = ring[(j-sense)%4]
            incoming[b] = ring[(j+2*sense)%4]
            labels.append(w[j])
            skirt.append(side)
        else:
            if incoming != outgoing or len(set(skirt)) != 10 or any(a==b for a,b in edges(tuple(labels))):
                continue
            rim = tuple(outgoing[v] for v in base)
            if len(set(rim)) != 10 or set(rim)&set(base):
                continue
            removed = {base_id,*skirt}
            fans = []
            for v in rim:
                fans.append(tuple(sorted(faces[i][1][faces[i][0].index(v)]
                                         for i in incidence[v] if i not in removed)))
            if len(set(fans)) != 1 or fans[0] not in ((3,4),(3,5)):
                continue
            cap = [f for i,f in enumerate(faces) if i not in removed]
            yield base_id, fans[0][1], cap, rim


def reference_cap(name):
    _,_,faces,_ = next(row for row in references() if row[0] == name)
    bottom, = (set(r) for r in faces if len(r)==10)
    top = [tuple(r) for r in faces if not bottom.intersection(r)]
    boundary = Counter(frozenset(e) for r in top for e in edges(r))
    adj = defaultdict(list)
    for e,d in boundary.items():
        if d==1:
            a,b=e
            adj[a].append(b)
            adj[b].append(a)
    assert len(adj)==10 and all(len(a)==2 for a in adj.values())
    rim = [min(adj)]
    while True:
        its = [v for v in adj[rim[-1]] if len(rim)==1 or v!=rim[-2]]
        v=min(its)
        if v==rim[0]:
            break
        rim.append(v)
    assert len(rim)==10
    cap = [(r,(len(r),)*len(r)) for r in top]
    return code(cut_antiprism(cap,tuple(rim)))


def run():
    direct = read('parquet-z-4433-direct.json.gz')['types']
    assert direct.keys() == read('parquet-z-4433-totals.json')['types'].keys()
    assert len(direct) == 64
    pos = fold_cosine(10,6,3)
    neg = fold_cosine(10,3,6)
    assert pos == -neg and REAL.gt(pos,0)
    for k in (4,5):
        assert REAL.gt(fold_cosine(10,3,k)+pos, 0)
        assert REAL.gt(fold_cosine(10,k,3)+neg, 0)
    catalogue = {}
    for key, model in sorted(direct.items()):
        fs = [(tuple(r),tuple(w)) for r,w in model['faces']]
        assert code(fs) == key
        for face,k,cap,rim in candidates(fs):
            rooted_cap = code(cap+[(rim,(110,)*10)])
            augmented = cut_antiprism(cap,rim)
            closed = code(augmented)
            if rooted_cap not in catalogue:
                geometry = verify_geometry(model,cap,rim,augmented)
            item = catalogue.setdefault(rooted_cap,dict(cap_pair=[3,k], closed=closed,
                            marked_cap=rooted_cap, facets=len(augmented),
                            cap_facets=len(cap), sources=[]))
            assert item['closed'] == closed and item['cap_pair']==[3,k]
            if not item['sources']:
                item['geometry'] = geometry
            item['sources'].append(dict(map=key,decagon_face=face))
    result = {}
    for k in (4,5):
        models = [r for r in catalogue.values() if r['cap_pair'][1] == k]
        result[k] = dict(physical_auxiliary_decagons=sum(len(r['sources']) for r in models),
                         marked_caps=len(models),closed_types=len({r['closed'] for r in models}))
    controls = {name:reference_cap(name) for name in ('J24','J25')}
    for name,k in (('J24',4),('J25',5)):
        assert controls[name] in {r['closed'] for r in catalogue.values() if r['cap_pair']==[3,k]}
    return dict(source_maps=len(direct),counts=result,reference_sections=controls,
                models=list(catalogue.values()),
                closed_types=len({r['closed'] for r in catalogue.values()}))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Exact certificate verification requires assertions.')
    with ctx.workprec(192):
        result=run()
    save(OUT/'parquet-c20-cap-controls.json',result)
    print(result['counts'],result['closed_types'])

"""Verify both phases of a cut pentagonal cupola on each C10 antiprism-belt parent."""
from collections import defaultdict
from flint import ctx
from parquet_c10_antiprism import T, SEED, symmetric_fold
from parquet_c10_witnesses import physical_belts
from parquet_c20_collar import code, unit
from parquet_f_cap_witnesses import add,cross,dot,scale,sub,verify_geometry
from parquet_gj_angle_checks import c,s,fold_cosine
from parquet_mixed_chains import REAL
from parquet_rim10_diminished import replace_cupola
from parquet_rim10_family_geometry import angles_for, cut_crowns,enclose
from parquet_rim10_known_maps import cupola
from parquet_sixty_q27_exact_read import read_exact
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT,read


def antiprism():
    co,si=-c(20),s(20)
    one,zero=REAL(1),REAL(0)
    h=(2*(1+c(10))-2*(1-co)).sqrt()
    points=[]
    x,y=one,zero
    for i in range(20):
        points.append((x,y,zero if i%2==0 else h))
        x,y=co*x-si*y,si*x+co*y
    faces=[(list(range(0,20,2)),SEED),(list(range(1,20,2)),SEED)]
    faces.extend(([(i+k)%20 for k in (0,1,2)],T) for i in range(20))
    return points,faces


def certify(points,faces):
    ring,word=faces[0];assert word==SEED
    edges=[sub(points[b],points[a]) for a,b in zip(ring,ring[1:]+ring[:1])]
    assert all(dot(e,e)==dot(edges[0],edges[0]) for e in edges)
    ctr=tuple(sum(points[v][i] for v in ring)/10 for i in range(3))
    out=unit(cross(edges[0],edges[1]))
    q=next(i for i in range(len(points)) if i not in ring)
    if REAL.cmp(dot(out,sub(points[q],ctr)),0)>0:out=scale(out,-1)
    points=[add(sub(p,ctr),out) for p in points]
    rows=[]
    for phase in (0,1):
        qp,fs,crown=replace_cupola(points,faces,0,phase)
        qp,fs=cut_crowns(qp,fs,[crown]);verify_geometry((qp,fs),(enclose(qp),fs),angles_for(fs))
        rotated=ring[phase:]+ring[:phase]
        key=code(faces[1:]+cupola(tuple(rotated),True,len(points)))
        assert key==code(fs)
        rows.append((key,dict(faces=fs,marks=list(physical_belts(fs)),phase=phase,
                               support_tests=sum(len(qp)-len(r) for r,_ in fs))))
    return rows


def run():
    for a,b in ((3,4),(4,3)):
        assert REAL.gt(symmetric_fold()+fold_cosine(10,a,b),0)
    parents=read('parquet-c10-antiprism-T.json');p,f=antiprism()
    assert code(f)==parents['standard'][0]
    data=[(code(f),p,f)]
    for k,r in parents['models'].items():
        ids=sorted(row['id'] for row in r['vertices']);id_to_idx={v:i for i,v in enumerate(ids)}
        points={v['id']:tuple(read_exact(x) for x in v['xyz']) for v in r['vertices']}
        data.append((k,[points[i] for i in ids],[([id_to_idx[v] for v in ring],tuple(w)) for ring,w in r['faces']]))
    maps={};parents_by_child=defaultdict(list)
    for parent,points,faces in data:
        for k,row in certify(points,faces):
            maps[k]=row;parents_by_child[k].append([parent,row['phase']])
    assert all(any(i==91 for _,i in m['marks']) for m in maps.values())
    return dict(parents=len(data),phases=2,distinct=len(maps),models=maps,preimages=parents_by_child)

if __name__=='__main__':
    with ctx.workprec(192):result=run()
    save(OUT/'parquet-c10-antiprism-seats.json.gz',result)
    print(result['parents'],result['distinct'])

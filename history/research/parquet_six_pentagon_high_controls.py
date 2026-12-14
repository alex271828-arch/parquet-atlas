"""Recompute vertex stations, edge mates and pentagon ports on archived six-pentagon maps."""
from collections import Counter,defaultdict
from parquet_f_cap_witnesses import oriented_faces
from parquet_site_hull_catalogue import load_catalogue
from parquet_six_pentagon_high_balance import (canonical,vertex_loss,ID,P,CROSS,features,beltports,pports,z_corners)
from parquet_small_z_five_controls import marks
from parquet_small_z_pentagon_frontier import partial_pentagons
from pp60_exhaust.collar_csp import NEXT,rot

ANGLE={60:3,90:4,108:5,120:6}


def check(faces):
    fs=oriented_faces([(tuple(vs),tuple(ANGLE[a] for a in d)) for vs,d in faces])
    darts={(a,vs[(j+1)%len(vs)]):(f,j) for f,(vs,w) in enumerate(fs) for j,a in enumerate(vs)}
    stars=defaultdict(list)
    rooted={}
    for f,(vs,w) in enumerate(fs):
        for j,a in enumerate(vs):
            g,k=f,j
            station=[]
            while True:
                v,s=fs[g]
                assert v[k]==a
                b=v[(k+1)%len(v)]
                station.append(ID[rot(s,k)])
                g,h=darts[b,a]
                k=(h+1)%len(fs[g][0])
                if g==f:break
            assert k==j
            rooted[f,j]=tuple(station)
            stars[a].append(canonical(tuple(station)))
    assert all(len(set(st))==1 for st in stars.values())
    verts={a:s[0] for a,s in stars.items()}
    assert sum(vertex_loss(s) for s in verts.values())==42-len(stars)
    endpoints=Counter(k for s in verts.values() for k,num in features(s).items() for _ in range(num))
    assert endpoints==Counter({tuple(sorted(CROSS[q] for q in k)):v for k,v in endpoints.items()})
    ports=Counter(port for s in verts.values() for port in pports(s))
    belts=Counter()
    for f,ring in partial_pentagons(fs):
        cuts=[tuple(head) for head,tail,closed in ring if closed and not tail]
        assert len(cuts)==5
        belts.update(beltports(tuple(cuts)))
    assert belts==ports
    for (a,b),(f,j) in darts.items():
        row=rooted[f,j];nxt=rooted[f,(j+1)%len(fs[f][0])]
        other,vertex=darts[b,a]
        assert NEXT[row[0]]==nxt[0] and NEXT[nxt[-1]]==row[1]
        assert rooted[other,vertex]==rot(nxt,-1)
        assert rooted[other,(vertex+1)%len(fs[other][0])]==rot(row,1)
    read=iter(marks(fs,only_five=False))
    actual=Counter(s for s in verts.values() for q in s if q in (1,3,6,8))
    check_z=Counter()
    for r,ws in read:
        mirror,mw=next(read)
        def corners(r,ws):
            return Counter(canonical(s) for s in z_corners(r,''.join(str(ID[w]) for w in ws)))
        assert corners(r,ws)==corners(mirror,mw)
        check_z.update(corners(r,ws))
    assert actual==check_z
    return len(verts)


if __name__=='__main__':
    catalogue=load_catalogue(6)
    orders=Counter(check(fs) for fs in catalogue.values())
    print(len(catalogue),'archive types checked',dict(sorted(orders.items())))

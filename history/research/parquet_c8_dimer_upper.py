"""Enumerate the second layer at the square pin using its common spatial rays."""
from itertools import product
from collections import Counter
from functools import cache
from flint import ctx,arb
from parquet_c8_dimer_square import pin
from parquet_c8_quad_tzt import cos,sin,root
from parquet_f_cap_witnesses import add,sub,scale,dot,cross
from parquet_hp_outer import ball
from parquet_c16_direct_caps import bracelets
from parquet_z_4444_continuous_cover import obligations

PATH={'T':(3,), 'Z':(6,6), 'S':(4,4), 'H':(6,6,6,6), 'G':(3,3)}
def prepared():
    x,y=map(ball,pin())
    h=arb(1)/2;o=arb(0);e=(arb(1),o,o)
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(8)*y,-cos(8)*y,root(1-y*y)
    u=sub(L,H);w=o,-y,L[2]
    r=cos(8),sin(8),o
    p=sub(w,u)
    ref=lambda v:(-v[0],v[1],v[2])
    rot=lambda v:(-v[1],v[0],v[2])
    pairs={'L':(scale(u,-1),p,3),'C':(e,w,4),'R':(ref(u),ref(w),3),'G':(ref(r),ref(p),6)}
    normals={k:scale(cross(a,b),1/sin(l)) for k,(a,b,l) in pairs.items()}
    assert all(dot(v,v).contains(1) for v in normals.values())
    # Distinct edges of the second disk carry distinct facet planes. A
    # coincidence with an earlier opposite face could only add local tests.
    upper=[]
    for n in normals.values():
        for j in range(4):
            upper.append(n)
            n=rot(n)
    assert all(dot(a,b)<1 for j,a in enumerate(upper) for b in upper[:j])
    trans=[('G','L'),('L','C'),('C','R'),('L','R'),('R','G')]
    ids={t:i for i,t in enumerate(trans)}
    hs=[-dot(normals[a],rot(normals[b]) if (a,b)==('G','L') else normals[b]) for a,b in trans]
    return ids,obligations(hs)

def upper_rim(stations,flanks,rect,ids):
    faces=[]
    for i,st in enumerate(stations):
        faces.append(('L',flanks[2*i]))
        if st=='Z':faces.append(('C','S'))
        faces.extend((('R',flanks[2*i+1]),('G',rect[i])))
    rim=[]
    for i,(side,kind) in enumerate(faces):
        path=PATH[kind]
        if len(path)<2:continue
        rim.extend(((a,),()) for a in path[1:-1])
        labs=[path[-1]];hs=[]
        j=i
        while True:
            m=(j+1)%len(faces)
            s,k=faces[m]
            hs.append(ids[faces[j][0],s])
            labs.append(PATH[k][0])
            if len(PATH[k])>1:break
            j=m
        rim.append((tuple(labs),tuple(hs)))
    return rim

def run():
    ids,(local,edge,crown)=prepared()
    rows={}
    for st in bracelets():
        word=''.join(st)
        counts=Counter();survive=[];rim_checks=[]
        for fl in product('TZ',repeat=8):
            for rg in product('HG',repeat=4):
                rim=upper_rim(st,fl,rg,ids)
                if any(local(a)[2]==() for a in rim):counts['vertex']+=1;continue
                remaining=[local(a)[2] for a in rim]
                # At the sole vertex-compatible assignment every new rim
                # corner is forced to be a single sector on the closing cap.
                assert all(len(rows)==1 and rows[0][4] for rows in remaining)
                caps=[rows[0][0] for rows in remaining]
                failed_edges=[i for i,a in enumerate(rim) if not edge(a,rim[(i+1)%len(rim)])]
                rim_checks.append(dict(flanks=''.join(fl),rectangle_tops=''.join(rg),
                                       chain_rows=rim,closing_labels=caps,failed_edges=failed_edges))
                if failed_edges:counts['edge']+=1;continue
                if any(not crown(rim[i-1],v,rim[(i+1)%len(rim)]) for i,v in enumerate(rim)):counts['spoke']+=1;continue
                survive.append((''.join(fl),''.join(rg)))
        print(word,counts,len(survive),survive[:5],flush=True)
        assert len(rim_checks)==1 and rim_checks[0]['flanks']=='T'*8 and rim_checks[0]['rectangle_tops']=='G'*4
        assert bool(survive)==(len(set(st))==1)
        rows[word]=dict(stats=counts,assignments=4096,survive=survive,upper_rims=rim_checks)
    return rows

if __name__=='__main__':
    from parquet_z_3344_paired_anchors import save
    from parquet_z_trivalent_totals import OUT
    with ctx.workprec(224):save(OUT/'parquet-c8-dimer-upper.json.gz',run())

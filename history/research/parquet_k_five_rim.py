"""Necessary whole-face and exposed-rim tests for the six degree-five K belts."""
from functools import cache
from itertools import product

from flint import arb

from parquet_k_belts import FIVE, Q, anchored_roof
from parquet_k_rim import CAT, LARGE, across, quadrilateral
from parquet_layer_links import angle, cross, dot, interval_outer_link
from parquet_mixed_chains import tri_cos
from parquet_hp_outer import ball, sin_from_cos
from parquet_octagon_33_rim import known_chain, sector_menu
from parquet_trivalent_ring import trig_ball

ROOFS = (((3,5),Q),((12,3),(3,6)),(Q,(3,6)),(Q,Q),((3,4,3),Q),((3,5,3),Q))


def five_spokes(x,y,sy=None):
    """Reconstruct the strict spherical pentagon in seed-edge coordinates."""
    half, sine = arb(1)/2, arb(3).sqrt()/2
    u, v = (1,0,0), (0,1,0)
    w = (half,sine*x,sine*sin_from_cos(x))
    z = (sine*y,half,sine*(sin_from_cos(y) if sy is None else sy))
    d = dot(w,z)
    if d < -half or d > 1:
        return None
    if not 1+d > 0 or not 1-d*d > 0:
        return (arb(0,1),)*3
    t = ((1-1/(2*(1+d)))/(1-d*d)).nonnegative_part().sqrt()
    m = tuple((a+b)/(2*(1+d)) + t*c for a,b,c in zip(w,z,cross(w,z)))
    rays = (u,w,m,z,v)
    for i in range(5):
        n = cross(rays[i],rays[(i+1)%5])
        if any(dot(n,rays[(i+j)%5]) > 0 for j in (2,3,4)):
            return None
    return tuple((dot(rays[i-1],rays[i+1])-half*half)/(sine*sine) for i in (1,2,3))


@cache
def fixed_side(kind):
    crown, eave = ROOFS[kind-1]
    path = ((12,eave),(6,crown),(6,crown[::-1]),(12,eave[::-1]))
    return ball(anchored_roof(path)[0])


def roof_spokes(kind,x):
    crown, eave = ROOFS[kind-1]
    if len(eave)==2:
        b = (tri_cos(*eave,12,False),)
        upper = tri_cos(12,*eave[::-1],False)
    else:
        pair = quadrilateral(12,eave,x)
        if pair is None:
            return
        upper,b = pair
    if len(crown)==2:
        a = (tri_cos(*crown,6,False),)
    else:
        pair = quadrilateral(6,crown,upper)
        if pair is None:
            return
        _,a = pair
    return a,b


def graph(kind,x,y,full=False,sy=None,crown_triangles=False,consistent=False):
    crown, eave = ROOFS[kind-1]
    data = roof_spokes(kind,x)
    lower = five_spokes(x,y,sy)
    if data is None or lower is None:
        return ()
    a,b = data
    belt = (crown,crown[::-1],eave[::-1],FIVE,FIVE,eave)
    spokes = (a,a[::-1],b[::-1],lower,lower[::-1],b)
    # A slot is an oriented arc on the external boundary of one incident
    # face. Edge triangles supply one sector and identify their two tips.
    slots = []
    for i, state in enumerate(belt):
        for k,label in enumerate(state[1:-1]):
            words = ((3,3,3),) if crown_triangles and i in (0,1) else CAT.corner_words(label)
            slots.append((tuple(w[1:] for w in words),spokes[i][k]))
        nxt = belt[(i+1)%6][0]
        slots.append((tuple(w[:1:-1] for w in CAT.edge_words(state[-1],nxt)),spokes[i][-1]))
    n = len(slots)
    anchors = [i for i,(words,_) in enumerate(slots) if all(len(w)>1 for w in words)]
    tables = []

    @cache
    def menu(labels,indices):
        folds = [slots[i][1] for i in indices]
        if 1 <= sum(map(angle,labels)) < 2:
            rays = known_chain(labels,folds)
            if dot(rays[0],rays[-1]) < trig_ball(30)[0]:
                return ((LARGE,arb(0,1),LARGE,arb(0,1),True),)
        return sector_menu(labels,folds)

    for i,j in zip(anchors, anchors[1:]+[anchors[0]+n]):
        indices = [k%n for k in range(i,j+1)]
        table = {}
        for path in product(*(slots[k][0] for k in indices)):
            labels = (path[0][-1],)
            keys = ()
            tips = []
            separators = []
            for k,word in zip(indices[1:],path[1:]):
                labels += (word[0],)
                keys += (k,)
                if len(word)>1:
                    tip = menu(labels,keys)
                    if tip==():
                        break
                    tips.append(tip)
                    separators.append(word)
                    labels,keys = (word[-1],),()
            else:
                if all(across(s[1:-1],l,r) for s,l,r in zip(separators,tips,tips[1:])):
                    table[path] = tips[0],tips[-1]
        if not table:
            return ()
        tables.append(table)
    tip_keys = []
    for i,j in zip(anchors,anchors[1:]+[anchors[0]+n]):
        indices = [k%n for k in range(i,j+1)]
        tip_keys.append(indices)

    def extended(word, known, previous, before):
        # An empty corner between consecutive nontriangular boundary faces
        # has just two known sectors. A direct rim edge continues the face
        # on its far side to this corner with exactly the same dihedral.
        if len(word) != 2 or known is None or previous is None:
            return True
        l, r, fold = known
        for state in previous:
            label, dihedral = (state[2],state[3]) if before else (state[0],state[1])
            if label==LARGE:
                return True
            for adj in CAT.neighbors(label):
                labels, folds = ((adj,l,r),(dihedral,fold)) if before else ((l,r,adj),(fold,dihedral))
                if interval_outer_link(labels,folds) is not False:
                    return True
        return False

    def pair(i,w,ends,z,next_ends):
        if w[-1]!=z[0] or not across(w[-1][1:-1],ends[1],next_ends[0]):
            return False
        j=(i+1)%len(tables)
        def boundary_two(path,idx,side):
            p,q=(0,1) if side==0 else (-2,-1)
            if len(path[p])>1 and len(path[q])>1:
                return (path[p][-1],path[q][0],slots[tip_keys[idx][q]][1])
        return (extended(w[-1],boundary_two(z,j,0),ends[1],True)
                and extended(w[-1],boundary_two(w,i,-1),next_ends[0],False))
    changed=True
    while changed:
        changed=False
        for i,table in enumerate(tables):
            j=(i+1)%len(tables)
            nxt=tables[j]
            left,right=set(),set()
            for w,ends in table.items():
                for z,next_ends in nxt.items():
                    if pair(i,w,ends,z,next_ends):
                        left.add(w)
                        right.add(z)
            if not left:
                return ()
            if len(left)<len(table) or len(right)<len(nxt):
                tables[i]={w:table[w] for w in left}
                tables[j]={z:nxt[z] for z in right}
                changed=True
    if consistent:
        tables = simultaneous(tables,anchors,slots,menu)
        if not tables:
            return ()
    return (tables,anchors,slots) if full else tuple(len(table) for table in tables)


def simultaneous(tables, anchors, slots, menu):
    # Every occurrence at both ends of a triangular panel is one and
    # the same vertex. Bind one realization of its link completion.
    n=len(slots)
    all_rows=[]
    def choices(m):
        return (None,) if m is None else tuple((s,) for s in m)
    for i,table in zip(anchors,tables):
        end=anchors[(anchors.index(i)+1)%len(anchors)]
        if end<=i:
            end+=n
        rows=[]
        for path in table:
            labels=(path[0][-1],)
            keys=()
            parts=[]
            for k,word in enumerate(path[1:],i+1):
                labels+=(word[0],)
                keys+=(k%n,)
                if len(word)>1:
                    parts.append((labels,keys,word,choices(menu(labels,keys))))
                    labels=(word[-1],)
                    keys=()
            for states in product(*(p[3] for p in parts)):
                if not all(across(part[2][1:-1],l,r) for part,l,r in zip(parts,states,states[1:])):
                    continue
                rows.append((path,states[0],states[-1],parts[0][:2],parts[-1][:2]))
        if not rows:
            return ()
        all_rows.append(rows)
    def enter(lab_key,src,forward):
        labels, keys = lab_key
        if len(labels)!=2 or src is None:
            return True
        label,fold = (src[0][2],src[0][3]) if forward else (src[0][0],src[0][1])
        if label == LARGE:
            return True
        known=tuple(slots[k][1] for k in keys)
        for adj in CAT.neighbors(label):
            le,fo = ((adj,)+labels,(fold,)+known) if forward else (labels+(adj,),known+(fold,))
            if interval_outer_link(le,fo) is not False:
                return True
        return False
    changed=True
    while changed:
        changed=False
        for i,rows in enumerate(all_rows):
            j=(i+1)%len(all_rows)
            nxt=all_rows[j]
            ok1,ok2=set(),set()
            for k,(p,_,r,_,ck) in enumerate(rows):
                for h,(q,l,_,cl,_) in enumerate(nxt):
                    if p[-1]!=q[0] or not across(p[-1][1:-1],r,l):
                        continue
                    if len(p[-1])==2 and (not enter(cl,r,True) or not enter(ck,l,False)):
                        continue
                    ok1.add(k)
                    ok2.add(h)
            if not ok1:
                return ()
            if len(ok1)<len(rows) or len(ok2)<len(nxt):
                all_rows[i]=[rows[k] for k in sorted(ok1)]
                all_rows[j]=[nxt[h] for h in sorted(ok2)]
                changed=True
    return all_rows

"""Discover short two-fold panel circuits by growing from contact vertices of a rigid face."""
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'regular-face-fold-intersections-v12/planner'))
from plan import topology
from discovery import grow_first, grow_second


class Surface:
    def __init__(self, cycles):
        self.faces, self.stars, edges = topology(cycles)
        self.neighbors = {v: set() for v in self.stars}
        for a,b in edges:
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        self.contacts = {}
        for v,star in self.stars.items():
            sizes = tuple(len(self.faces[j]) for _,_,j in star)
            if sizes in ((3,5,3,5),(5,3,5,3)):
                self.contacts[v] = tuple(j for _,_,j in star)

    def opposite_panel(self, vertex, before, after, base):
        ids = self.contacts[vertex]
        def tip(other):
            triangles = [tuple(x for x in self.faces[j] if x not in (vertex,other))
                         for j in ids if len(self.faces[j])==3 and other in self.faces[j]]
            if len(triangles)!=1:
                return None
            return triangles[0][0]
        a,b = tip(before),tip(after)
        if a is None or b is None or a==b:
            return None
        for fi in ids:
            if fi != base and len(self.faces[fi])==5:
                order = ordered_face(self.faces[fi],vertex,a)
                if order is not None and order[-1]==b:
                    return order,fi
        return None



def ordered_face(face, first, following):
    if first not in face:
        return None
    j = face.index(first)
    for sign in (1,-1):
        if face[(j+sign)%len(face)]==following:
            return [face[(j+k*sign)%len(face)] for k in range(len(face))]
    return None


def views(s):
    """Seed a rigid pentagon with a flanking triangular fold at each of two contacts."""
    for j,f in enumerate(s.faces):
        if len(f)!=5:
            continue
        for i in range(5):
            for sign in (1,-1):
                ordered = [f[(i+k*sign)%5] for k in range(5)]
                a,b,c,d,e = ordered
                if b not in s.contacts or d not in s.contacts:
                    continue
                left = s.opposite_panel(b,a,c,j)
                right = s.opposite_panel(d,c,e,j)
                if left is None or right is None:
                    continue
                yield j,ordered,left,right


def first_closures(s, base, left, right, occupied, counts):
    """Compile compatible first closures discovered in the sphere-placement search."""
    a,b,c,d,e = base
    _,lt,lf,ln,li = left
    _,ri,rn,rf,rt = right
    seen = set()
    for path,(fi,x,one,two) in grow_first(s,occupied):
        counts['discovered_first_closing_walks'] += 1
        # These checks belong to the optimized spatial opcode, not the growth
        # rule. Lists of centers are normalized because both sphere signs exist.
        if len(path)!=3 or len(s.faces[fi])!=5 or path[0][0]!=x:
            continue
        centers = dict(path)
        if centers[x][0]!=c or set(centers[x][1:])!={li,ri}:
            continue
        for y,z in permutations((one,two)):
            if (y not in centers or z not in centers or centers[y][0]!=li or
                    set(centers[y][1:])!={ln,x} or centers[z][0]!=ri or
                    set(centers[z][1:])!={rn,x}):
                continue
            order = ordered_face(s.faces[fi],x,y)
            if order is None or order[-1]!=z or set(order[2:-1]) & occupied:
                continue
            if tuple(order) in seen:
                continue
            seen.add(tuple(order))
            yield order,fi,[(x,[c,li,ri]),(y,[li,ln,x]),(z,[ri,rn,x])]


def second_closures(s, panel, first_fi, left, occupied, counts):
    """Compile a supported second closing bar from all one-contact, two-lift walks."""
    bridge,first_left,terminal,terminal_next,first_right = panel
    _,tip,left_far,left_next,inner = left
    for (side,anchors),contact,developed,(closing,centers),extra in grow_second(s,occupied):
        counts['discovered_second_closing_walks'] += 1
        if (contact!=terminal or anchors[0]!=first_left or set(anchors[1:])!={left_next,terminal}
                or centers[0]!=left_next or set(centers[1:])!={left_far,side}):
            continue
        transfer=s.opposite_panel(contact,first_left,terminal_next,first_fi)
        if transfer is None:
            continue
        opposite,fi=transfer
        if opposite[1]!=side or opposite[2]!=extra or set(opposite[1:]) & occupied:
            continue
        yield opposite,fi,closing,[(side,[first_left,left_next,terminal]),
                                   (closing,[left_next,left_far,side])]


def find_fragments(cycles):
    s = Surface(cycles)
    candidates = []
    counts = Counter()
    for bi,base,(left,li),(right,ri) in views(s):
        counts['seed_flags'] += 1
        known = set(base+left+right)
        if len(known)!=13:
            continue
        for panel,pi,lifts in first_closures(s,base,left,right,known,counts):
            counts['one_closure'] += 1
            for opposite,oi,closing,rest in second_closures(s,panel,pi,left,known|set(panel),counts):
                occupied=known|set(panel)|set(opposite)|{closing}
                if len(occupied)!=23:
                    continue
                a,b,c,d,e=base
                _,lt,lf,ln,linn=left
                _,rinn,rn,rf,rt=right
                x,y,t,tn,z=panel
                _,side,far,other,partner=opposite
                roles=dict(base0=a,base1=b,base2=c,base3=d,base4=e,
                           left_tip=lt,left_inner=linn,left_far=lf,left_next=ln,
                           right_tip=rt,right_inner=rinn,right_next=rn,right_far=rf,
                           bridge=x, first_left=y,first_right=z,terminal=t,terminal_next=tn,
                           second_left=side,terminal_partner=partner,terminal_far=far,
                           terminal_other=other,second_right=closing)
                face_ids=[j for j,f in enumerate(s.faces) if set(f)<=occupied]
                centers=[v for v in occupied if all(j in face_ids for _,_,j in s.stars[v])]
                if not {b,d,t} <= set(centers):
                    continue
                counts['two_closures']+=1
                candidates.append(dict(angle_chart='two_contact_pentagon_fan_v1',roles=roles,
                        anchor_face=bi,seed_edges=[[a,b],[d,e]],panel_faces=[bi,li,ri,pi,oi],
                        patch_faces=face_ids,full_stars=sorted(centers),vertices=sorted(occupied),
                        lifts=[dict(vertex=v,centers=centers) for v,centers in lifts+rest],
                        closures=[dict(vertices=[y,z],face=pi,measure='pentagon_diagonal_squared'),
                                  dict(vertices=[closing,far],measure='side_squared')]))
    # All candidates have five lifts. Prefer early constraints and as many complete
    # stars as the continuation provides. Labels only break ties among equal scores.
    candidates.sort(key=lambda p:(len(p['lifts']),-len(p['full_stars']),len(p['patch_faces']),
                                  tuple(p['roles'][f'base{i}'] for i in range(5))))
    return candidates,dict(counts)


def select(cycles):
    plans,counts=find_fragments(cycles)
    return dict(**plans[0],search=counts) if plans else dict(angle_chart=None,search=counts)


if __name__=='__main__':
    import argparse
    import json
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    raw=json.loads(args.input.read_text())
    plans,search=find_fragments(raw['faces'] if isinstance(raw,dict) else raw)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(dict(search=search,plans=plans),indent=2)+'\n')

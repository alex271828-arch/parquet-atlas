"""Support certificates and unlabelled recognition tests for decorated dodecahedra."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import ctx

from parquet_decagon_333_closures import verified_code
from parquet_f_cap_witnesses import cross, dot, sub, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig
from parquet_rim10_arc_witnesses import add_cupolas, regular_parent
from parquet_rim8_control_closures import read_mark
from parquet_rim8_incidence import reverse_arc
from parquet_sixty_ncap_witnesses import bevel, platonic


ROOT = Path(__file__).resolve().parents[1]


def enclose(points):
    return [tuple(map(ball,p)) for p in points]


def support_function(points, ring):
    a,b,c = (points[v] for v in ring[:3])
    normal = cross(sub(b,a), sub(c,a))
    height = dot(normal,a)
    assert height>0 or height<0
    sign = 1 if height>0 else -1
    return lambda p: sign*(height-dot(normal,p))


def cupola_supports():
    """Reduce all gluing inequalities to one seat by dodecahedral transitivity.

    Its five vertex truncations must stay at their regular depth. The largest
    possible core then has fifteen off-seat dodecahedron vertices and fifteen
    truncation points on those five old vertex triangles. A core with any of
    the other allowed vertex or edge cuts is contained in this hull.
    """
    old,graph,pentagons = platonic(10)
    points,faces,_,_ = regular_parent()
    seat = 20
    cap,facets = add_cupolas(points,faces,[seat])
    boxes = enclose(cap)
    crown = boxes[len(points):]
    compatible = [i for i,p in enumerate(pentagons) if not set(p)&set(pentagons[0])]
    assert len(compatible)==6
    other_crowns = []
    for i in compatible:
        other,_ = add_cupolas(points,faces,[20+i])
        other_crowns.extend(enclose(other[len(points):]))
    off_seat = enclose([p for i,p in enumerate(old) if i not in pentagons[0]])
    seat_stubs = {v for i in pentagons[0] for v in faces[i][0]}
    assert len(off_seat)==len(seat_stubs)==15 and len(crown)==5
    cap_facets = [r for r,_ in facets if max(r)>=len(points)]
    assert len(cap_facets)==11
    for ring in cap_facets:
        slack = support_function(boxes,ring)
        assert all(slack(p)>0 for p in off_seat+other_crowns)
        assert all(slack(boxes[v])>0 for v in seat_stubs-set(ring))
        assert all(slack(boxes[v])>0 for v in range(len(points),len(cap)) if v not in ring)
    # In the reverse direction all crown points lie strictly in the halfspaces
    # of other original panels and in all regular-depth truncation halfspaces.
    # A protected edge touches the seat and cannot be beveled. For every
    # eligible edge at least one summand of its zero-depth slack is strict.
    for i,(ring,_) in enumerate(faces):
        if i != seat:
            slack = support_function(boxes,ring)
            assert all(slack(p)>0 for p in crown)
    return {"representative_seat":seat,"cap_planes":len(cap_facets),
            "original_off_seat_vertices":len(off_seat),"retained_seat_stubs":len(seat_stubs),
            "compatible_other_seats":len(compatible),"other_crown_points":len(other_crowns),
            "retained_core_planes":len(faces)-1}


def cut_crowns(points, faces, groups):
    """Halve heights of the chosen pentagonal cupolas, leaving their bases fixed."""
    belongs = {v:k for k,group in enumerate(groups) for v in group}
    kept = {i:j for j,i in enumerate(i for i in range(len(points)) if i not in belongs)}
    result = [points[i] for i in kept]
    crossing,panels = {},[]
    section = [defaultdict(list) for _ in groups]
    for ring,word in faces:
        if all(v in belongs for v in ring):
            assert word==(5,)*5 and len({belongs[v] for v in ring})==1
            continue
        vertices,angles,ends = [],[],[]
        for k,(a,b) in enumerate(zip(ring,ring[1:]+ring[:1])):
            if a not in belongs:
                vertices.append(kept[a])
                angles.append(word[k])
            if (a in belongs)==(b in belongs):
                continue
            assert word in ((3,)*3,(4,)*4)
            key = tuple(sorted((a,b)))
            if key not in crossing:
                crossing[key] = len(result)
                result.append(tuple((u+v)/2 for u,v in zip(points[a],points[b])))
            v = crossing[key]
            vertices.append(v)
            angles.append(6 if len(word)==3 else 4)
            ends.append((belongs[a if a in belongs else b],v))
        if ends:
            (i,a),(j,b) = ends
            assert i==j
            section[i][a].append(b)
            section[i][b].append(a)
        panels.append((vertices,tuple(angles)))
    for link in section:
        assert len(link)==10 and all(len(n)==2 for n in link.values())
        a = min(link)
        ring = [a,min(link[a])]
        while len(ring)<10:
            v, = set(link[ring[-1]])-{ring[-2]}
            assert v not in ring
            ring.append(v)
        assert a in link[ring[-1]]
        panels.append((ring,(10,)*10))
    return result,panels


def recover_crowns(faces):
    """The opposite side of a wall rectangle meets an old vertex triangle or Z."""
    uses = defaultdict(list)
    for j,(r,_) in enumerate(faces):
        for a,b in zip(r,r[1:]+r[:1]):
            uses[tuple(sorted((a,b)))].append(j)
    assert all(len(ids)==2 for ids in uses.values())
    tops = []
    for j,(ring,word) in enumerate(faces):
        if word not in ((5,)*5,(10,)*10):
            continue
        walls = 0
        for a,b in zip(ring,ring[1:]+ring[:1]):
            k, = set(uses[tuple(sorted((a,b)))])-{j}
            rect,labels = faces[k]
            if labels!=(4,)*4:
                continue
            c,d = set(rect)-{a,b}
            across, = set(uses[tuple(sorted((c,d)))])-{k}
            other = sorted(faces[across][1])
            if other in ([3,3,3],[3,3,6,6]):
                walls += 1
        if walls:
            assert walls==5
            tops.append(j)
    return tops


def angles_for(faces):
    return {120//k:(-trig(k,True)[0],trig(k,True)[1]) for _,w in faces for k in w}


def cap_controls():
    points,faces,edges,_ = regular_parent()
    triple = next(seats for seats in combinations(range(20,32),3)
                  if all(not set(faces[a][0])&set(faces[b][0]) for a,b in combinations(seats,2)))
    augmented,panels = add_cupolas(points,faces,triple)
    eligible = [r for r in edges.values() if all(not set(r)<=set(faces[a][0]) for a in triple)]
    beveled,panels = bevel(augmented,panels,eligible)
    groups = [r for r,w in panels if w==(5,)*5]
    assert len(groups)==3
    for k in range(4):
        clipped,f = cut_crowns(beveled,panels,groups[:k])
        verify_geometry((clipped,f),(enclose(clipped),f),angles_for(f))
        recognized = sorted(len(f[j][0]) for j in recover_crowns(f))
        assert recognized==[5]*(3-k)+[10]*k
    return {"three_cupola_seats":triple,"all_eligible_bevels":len(eligible),
            "horizontal_sections_tested":[0,1,2,3]}


def collapse_coincident(points, faces):
    """Contract zero length polygon edges, summing exterior turns at coincidence."""
    unique,ids = [],[]
    for p in points:
        if p not in unique:
            unique.append(p)
        ids.append(unique.index(p))
    panels = []
    for ring,word in faces:
        sequence = [(ids[v],120//k) for v,k in zip(ring,word)]
        i = next(i for i,(v,_) in enumerate(sequence) if v!=sequence[i-1][0])
        verts,turns = [],[]
        for v,t in sequence[i:]+sequence[:i]:
            if verts and verts[-1]==v:
                turns[-1] += t
            else:
                verts.append(v)
                turns.append(t)
        assert all(120%t==0 for t in turns) and len(set(verts))==len(verts)
        panels.append((verts,tuple(120//t for t in turns)))
    return unique,panels


def one_deep_example():
    points,faces,edges,seeds = regular_parent()
    _,graph,pentagons = platonic(10)
    close = {0}|set(graph[0])
    seat = next(i for i,p in enumerate(pentagons) if not set(p)&close)
    boundary = [r for e,r in edges.items() if set(e)<=set(pentagons[seat])]
    selected = [edges[e] for e in seeds[:2]]+boundary
    assert len(boundary)==5
    p,f = bevel(points,faces,selected,[REAL(1)/4]*2+[REAL(1)/2]*5)
    p,f = collapse_coincident(p,f)
    code = verified_code(p,f,angles_for(f))
    assert not recover_crowns(f)
    label_counts = Counter(tuple(sorted(w)) for _,w in f)
    assert label_counts[(5,)*5]==1 and label_counts[(10,)*10]==11
    degrees = Counter(Counter(v for r,_ in f for v in r).values())
    assert degrees[4]==5
    paths = [tuple(map(tuple,r['path'])) for r in json.loads(
        (ROOT/'output/parquet-rim10-arc-table.json').read_text())['orientations']]
    rim,_,_ = read_mark(f,0,n=10)
    mirror = tuple(reverse_arc(p) for p in reversed(rim))
    key = min(tuple(paths.index(p)+1 for p in r) for r in (rim,mirror))
    return {"deep_face_index":seat,"rim":key,"selected_edges":len(selected),
            "VEF":(len(p),sum(len(r) for r,_ in f)//2,len(f)),
            "vertex_degrees":dict(degrees),"face_multiset":[(w,n) for w,n in sorted(label_counts.items())],
            "unmarked_map_sha256":sha256(repr(code).encode()).hexdigest()}


def census():
    with ctx.workprec(192):
        return {"whole_cupola_supports":cupola_supports(),"whole_and_cut_controls":cap_controls(),
                "one_collapsed_pentagon":one_deep_example()}


if __name__ == '__main__':
    print(json.dumps(census(),indent=2))

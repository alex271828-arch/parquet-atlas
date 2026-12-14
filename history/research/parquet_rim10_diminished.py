"""An exact marked closure obtained by diminishing a collapsed pentagonal panel."""
import json
from collections import Counter, defaultdict
from hashlib import sha256
from math import atan2
from pathlib import Path

from flint import ctx

from parquet_decagon_333_closures import verified_code
from parquet_f_cap_witnesses import add, canonical_map, cross, dot, scale, sub
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig
from parquet_rim8_control_closures import read_mark
from parquet_rim8_incidence import reverse_arc
from parquet_rim10_family_geometry import angles_for, cut_crowns
from parquet_sixty_ncap_witnesses import platonic


ROOT = Path(__file__).resolve().parents[1]


def intersection(normals, deficits):
    a,b,c = normals
    x,y,z = (1-k for k in deficits)
    bc,ca,ab = cross(b,c),cross(c,a),cross(a,b)
    return scale(add(add(scale(bc,x),scale(ca,y)),scale(ab,z)), 1/dot(a,bc))


def corner(prev, center, nxt):
    u,v = sub(prev,center),sub(nxt,center)
    square = dot(u,v)**2
    norms = dot(u,u)*dot(v,v)
    cosine_sign = REAL.cmp(dot(u,v),0)
    label, = (k for k in (3,4,5,6,10)
              if (1 if k==3 else 0 if k==4 else -1)==cosine_sign
              and square == norms*trig(k,True)[0]**2)
    return label


def solid(diminish, center_count=1, seed_bevels=True, *, extra_bevels=()):
    old, graph, pentagons = platonic(10)
    incidences = {v:tuple(i for i,face in enumerate(pentagons) if v in face) for v in graph}
    centers = tuple(i for i,face in enumerate(pentagons)
                    if all(not set(face)&set(pentagons[j]) for j in incidences[0]))
    assert len(centers)==3 and len(set.intersection(*(set(pentagons[i]) for i in centers)))==1
    centers = centers[:center_count]
    deep = {j for j,face in enumerate(pentagons) if any(set(face)&set(pentagons[i]) for i in centers)}
    assert not deep.intersection(incidences[0])
    optional = {tuple(sorted((0,w))) for w in sorted(graph[0])[:2]} if seed_bevels else set()
    optional.update(extra_bevels)
    return decorated_solid(old, graph, pentagons, centers, deep, optional, diminish)


def decorated_solid(old, graph, pentagons, centers, deep, selected, diminish):
    """Build and verify the support-plane model for prescribed decorations."""
    incidences = {v:tuple(i for i,face in enumerate(pentagons) if v in face) for v in graph}
    epsilon = REAL(1)/100
    panels = []
    for face in pentagons:
        middle = tuple(sum(old[v][j] for v in face)/5 for j in range(3))
        panels.append(scale(middle,1/dot(middle,middle)))
    edge_depths = {}
    for v in graph:
        for w in graph[v]:
            if w > v:
                pair = set(incidences[v]) & set(incidences[w])
                d = len(pair & deep)
                edge_depths[v,w] = epsilon*(d if d else REAL(1)/4 if (v,w) in selected else 0)

    planes = [(('panel',i), a, 1-2*epsilon if i in centers and diminish else 1)
              for i,a in enumerate(panels)]
    for (v,w), b in edge_depths.items():
        if not b:
            continue
        i,j = set(incidences[v]) & set(incidences[w])
        planes.append((('edge',v,w),add(panels[i],panels[j]),2-b))
    points = []
    for v,fs in incidences.items():
        d = len(deep.intersection(fs))
        t = epsilon*(max(1,d)+1)
        normals = [panels[i] for i in fs]
        planes.append((('vertex',v),add(add(*normals[:2]),normals[2]),3-t))
        for w in graph[v]:
            edge = tuple(sorted((v,w)))
            b = edge_depths[edge]
            i, = set(fs) - set(incidences[w])
            j,k = set(fs)-{i}
            for a,c in ((j,k),(k,j)):
                values = {i:t-b,a:b,c:0}
                p = intersection(normals,[values[f] for f in fs])
                if p not in points:
                    points.append(p)
    if diminish:
        points = [p for p in points if all(REAL.le(dot(panels[i],p),1-2*epsilon) for i in centers)]
        if len(centers)==3:
            # The three shifted support planes meet at a new point. Every
            # other section vertex is already a vertex of the original hull.
            points.append(intersection([panels[i] for i in centers], [2*epsilon]*3))
    faces, descriptors = [], []
    for name,n,h in planes:
        slacks = [h-dot(n,p) for p in points]
        assert all(REAL.ge(s,0) for s in slacks)
        r = [i for i,s in enumerate(slacks) if s==0]
        if len(r)<3:
            continue
        mid = tuple(sum(points[v][j] for v in r)/len(r) for j in range(3))
        a = sub(points[r[0]],mid)
        b = cross(n,a)
        r.sort(key=lambda v:atan2(float(ball(dot(b,sub(points[v],mid)))),
                                  float(ball(dot(a,sub(points[v],mid))))))
        words = tuple(corner(points[r[i-1]],points[v],points[r[(i+1)%len(r)]])
                      for i,v in enumerate(r))
        faces.append((r,words))
        descriptors.append(name)
    code = verified_code(points,faces,angles_for(faces))
    used = {v for r,_ in faces for v in r}
    assert len(used)==len(points)
    return centers, deep, descriptors, points, faces, code


def replace_cupola(points,faces,base,triangular_side):
    """The triangular walls meet alternate base sides, starting at the given one."""
    ring,word = faces[base]
    assert word==(10,)*10
    ring = ring[triangular_side:]+ring[:triangular_side]
    center = tuple(sum(points[v][i] for v in ring)/10 for i in range(3))
    normal = scale(center,1/dot(center,center).sqrt())
    sides = [sub(points[b],points[a]) for a,b in zip(ring,ring[1:]+ring[:1])]
    a,b = (dot(x,x).sqrt() for x in sides[:2])
    assert all(dot(x,x)==s*s for x,s in zip(sides,[a,b]*5))
    # The apex of the equilateral wall of side a lies at radius r above
    # its midpoint ray. The opposite side of each rectangular wall has width b.
    midpoint_rays = [sub(scale(add(points[ring[k]],points[ring[k+1]]),REAL(1)/2),center)
                     for k in range(0,10,2)]
    apothem = dot(midpoint_rays[0],midpoint_rays[0]).sqrt()
    radius = b/(2*trig(10,True)[1])
    height = (3*a*a/4-(apothem-radius)**2).sqrt()
    crown = list(range(len(points),len(points)+5))
    updated = points+[add(add(center,scale(normal,height)),scale(ray,radius/apothem))
                      for ray in midpoint_rays]
    model = faces[:base]+faces[base+1:]+[(crown,(5,)*5)]
    for i in range(5):
        v,w,z = (ring[(2*i+j)%10] for j in range(3))
        model.append(([v,w,crown[i]],(3,)*3))
        model.append(([w,z,crown[(i+1)%5],crown[i]],(4,)*4))
    return updated,model,crown


def recover_gyration(faces):
    """Locate the five pentagons abutting T or Z, and remove that cupola disk."""
    uses = defaultdict(list)
    for i,(r,w) in enumerate(faces):
        for a,b in zip(r,r[1:]+r[:1]):
            uses[frozenset((a,b))].append(i)
    base_edges = []
    upper_vertices,side_faces = set(),set()
    for edge,pair in uses.items():
        i,j = sorted(pair,key=lambda k:len(faces[k][1]))
        if faces[j][1]!=(5,)*5 or sorted(faces[i][1]) not in ([3]*3,[3,3,6,6]):
            continue
        base_edges.append(edge)
        side_faces.add(i)
        upper_vertices.update(set(faces[i][0])-edge)
    assert len(base_edges)==len(side_faces)==5 and len(upper_vertices) in (5,10)
    crown, = (i for i,(r,w) in enumerate(faces) if set(r)==upper_vertices)
    ring,_ = faces[crown]
    walls = {i for a,b in zip(ring,ring[1:]+ring[:1])
             for i in uses[frozenset((a,b))] if faces[i][1]==(4,)*4}
    disk = {crown}|side_faces|walls
    assert len(walls)==5 and len(disk)==11
    boundary = defaultdict(list)
    for e,pair in uses.items():
        if len(set(pair)&disk)==1:
            u,v = sorted(e)
            boundary[u].append(v)
            boundary[v].append(u)
    assert len(boundary)==10 and all(len(n)==2 for n in boundary.values())
    v = min(boundary)
    circuit = [v,min(boundary[v])]
    while len(circuit)<10:
        a, = set(boundary[circuit[-1]])-{circuit[-2]}
        assert a not in circuit
        circuit.append(a)
    assert v in boundary[circuit[-1]]
    result = [f for i,f in enumerate(faces) if i not in disk]
    return canonical_map(result+[(circuit,(10,)*10)])


def census():
    with ctx.workprec(192):
        (center,), deep, old_names, old_points, before, old_code = solid(False)
        _, _, names, points, faces, code = solid(True)
        missing = set(old_names)-set(names)
        assert Counter(n[0] for n in missing)=={'edge':5,'vertex':5}
        removed = [before[old_names.index(n)][1] for n in missing]
        assert Counter(removed)=={(3,)*3:5,(4,)*4:5}
        crown = ('panel',center)
        assert before[old_names.index(crown)][1]==(5,)*5
        ring,word = faces[names.index(crown)]
        assert word==(10,)*10
        adj = []
        for a,b in zip(ring,ring[1:]+ring[:1]):
            (k,w), = ((i,w) for i,(r,w) in enumerate(faces) if {a,b}<=set(r) and names[i]!=crown)
            adj.append((names[k],w))
        assert Counter(w for _,w in adj)=={(5,)*5:5,(4,)*4:5}
        assert all(adj[i][1]!=adj[i-1][1] for i in range(10))
        # Every removed wall or triangle meets the cutting plane along an
        # original edge or an original vertex. No new section vertices occur.
        clipped = set(missing)|{crown}
        cut_set = [set(before[old_names.index(n)][0]) for n in clipped]
        assert len(set.union(*cut_set))==15 and len(old_points)==len(points)+5
        seed = names.index(('vertex',0))
        arcs = read_mark(faces,seed,n=10)[0]
        paths = [tuple(map(tuple,row["path"])) for row in json.loads(
            (ROOT/"output/parquet-rim10-arc-table.json").read_text())["orientations"]]
        rim = min(tuple(paths.index(p)+1 for p in row) for row in (arcs,tuple(reverse_arc(p) for p in reversed(arcs))))
        key = lambda w:min(z[i:]+z[:i] for z in (w,w[::-1]) for i in range(len(w)))
        counts = Counter(key(w) for _,w in faces)
        assert all(len(set(w))==1 or w in ((3,3,6,6),(3,6,3,6),(3,6,6,6,6)) for w in counts)
        _,_,envelope_names,envelope,envelope_faces,_ = solid(True,seed_bevels=False)
        base = envelope_names.index(crown)
        er,_ = envelope_faces[base]
        # Match the triangle-on-pentagon orientation independently of vertex IDs.
        phase, = (k for k in (0,1)
                  if any(w==(5,)*5 and {er[k],er[k+1]}<=set(r) for r,w in envelope_faces))
        ep,ef,etop = replace_cupola(envelope,envelope_faces,base,phase)
        verified_code(ep,ef,angles_for(ef))
        cp,cf = cut_crowns(ep,ef,[etop])
        verified_code(cp,cf,angles_for(cf))
        gyrated = []
        for phase in (0,1):
            p,f,top = replace_cupola(points,faces,names.index(crown),phase)
            whole = verified_code(p,f,angles_for(f))
            if len(adj[phase][1])==4:
                assert whole==old_code
                continue
            assert whole!=old_code and whole!=code
            clipped,cut_faces = cut_crowns(p,f,[top])
            cut = verified_code(clipped,cut_faces,angles_for(cut_faces))
            assert cut!=whole and cut!=old_code and cut!=code
            for state,vertices,polygons,m in (("whole",p,f,whole),("cut",clipped,cut_faces,cut)):
                assert sum(key(w)==(3,6,6,6,6) for _,w in polygons)==1
                mark, = (j for j,(_,w) in enumerate(polygons) if key(w)==(3,6,6,6,6))
                assert read_mark(polygons,mark,n=10)[0]==arcs
                assert recover_gyration(polygons)==code
                gyrated.append({"crown":state,
                                "VEF":(len(vertices),sum(len(r) for r,_ in polygons)//2,len(polygons)),
                                "rim":rim,"unmarked_map_sha256":sha256(repr(m).encode()).hexdigest()})
        interactions = []
        for count in (2,3):
            centers,_,supports,_,polygons,_ = solid(True,center_count=count)
            sections = [key(polygons[supports.index(('panel',j))][1]) for j in centers]
            assert all(set(w)=={5,10} for w in sections) and len(set(sections))==1
            interactions.append({"simultaneous_centers":count,"common_section_word":sections[0]})
        return {"deep_original_panels":sorted(deep),"diminished_center":center,
                "epsilon":"1/100","optional_edges":[(0,k) for k in sorted(platonic(10)[1][0])[:2]],
                "VEF_before":(len(old_points),sum(len(r) for r,_ in before)//2,len(before)),
                "VEF":(len(points),sum(len(r) for r,_ in faces)//2,len(faces)),
                "new_decagon_neighbors":[{"original_support":n,"word":w} for n,w in adj],
                "marked_old_vertex":0,"rim":rim,
                "face_multiset":[(w,n) for w,n in sorted(counts.items())],
                "reversed_cupola":gyrated,
                "maximal_gyration_core":{"extra_deep_faces":0,"optional_edges":0,
                                         "vertices":len(envelope),"whole_and_cut_verified":True},
                "interacting_diminutions":interactions,
                "unmarked_map_sha256":sha256(repr(code).encode()).hexdigest()}


if __name__ == "__main__":
    print(json.dumps(census(),indent=2))

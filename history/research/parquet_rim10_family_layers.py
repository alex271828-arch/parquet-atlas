"""Compare all joined strip and bridge words with actual dodecahedral decorations."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
import json
from pathlib import Path

from parquet_rim10_family_markings import marked_frame
from parquet_rim10_strips import reflected_assignment


ROOT = Path(__file__).resolve().parents[1]
KEEP = ((3,10),(10,3))
BEVEL = ((6,4),(4,6))
CUPOLA = ((3,4,3),(3,4,3))
# The state identifies the edge and the face on its far side. A collapsed
# face forces the edge bevel. The cupola's triangular wall becomes Z on a cut.
BLOCKS = {'U':(KEEP,(10,)*10),'D':(BEVEL,(4,)*4),'P':(BEVEL,(4,)*4),
          'W':(CUPOLA,(3,)*3),'C':(CUPOLA,(3,3,6,6))}


def read_assignments(data):
    ids,reflect = {},{}
    for arc in data['orientations']:
        path = tuple(map(tuple,arc['path']))
        for i,row in enumerate(arc['assignments'],1):
            edges = tuple(map(tuple,row['edge_words']))
            corners = tuple(map(tuple,row['corner_words']))
            ids[path,edges,corners] = (arc['id'],i)
            reflect[arc['id'],i] = (arc['reverse_id'],*reflected_assignment(edges,corners))
    paths = [tuple(map(tuple,r['path'])) for r in data['orientations']]
    return ids,{a:ids[paths[j-1],edges,corners] for a,(j,edges,corners) in reflect.items()}


def corner_facet(left,right,third_beveled):
    """Word at the old vertex between two blocks of the same seed side panel.

    Its first two corners belong to the common (uncollapsed) seed side panel.
    With all three edge bevels, this vertex triangle would be a hexagon.
    Omitting a bevel leaves its tip intact; collapsing an outside panel
    merges the two corners at the ends of its vanished chord into one tip.
    """
    x,y = left in 'DP',right in 'DP'
    middle = [6,6] if third_beveled else [3]
    if left=='P':
        assert third_beveled
        middle[-1] = 3
    if right=='P':
        assert third_beveled
        middle[0] = 3
    return ((6 if x else 3,6 if y else 3) + ((6,) if y and right!='P' else ())
            + tuple(middle) + ((6,) if x and left!='P' else ()))


def crossing_facet(left,right,seed_edge_beveled):
    """At a bridge both visible sides face the same outside core face."""
    assert (left=='P')==(right=='P')
    x,y = left in 'DP',right in 'DP'
    remaining = (3,) if left=='P' else (6,)*(int(x)+int(y))
    return ((6 if x else 3,) + ((6,6) if seed_edge_beveled else (3,))
            + (6 if y else 3,) + remaining)


def family_layers(data,ids):
    _,_,positions,bounds,_,_ = marked_frame()
    visible = sorted({j for _,j in positions})
    crossing_edges = []
    for i in (0,1,3,4,6,7):
        e, = bounds[positions[i][1]]&bounds[positions[i+1][1]]
        crossing_edges.append(e)
    accessible = {e for e,_ in positions}|set(crossing_edges)
    assert len(visible)==6 and len(accessible)==15
    admissible_rims = {tuple(r['rim']) for r in data['joined_rims']['admitted_rims']}

    @cache
    def strip(names,bits):
        parts = [BLOCKS[s] for s in names]
        path = sum((p for p,_ in parts),())
        words = (parts[0][1],corner_facet(names[0],names[1],bits[0]),parts[1][1],
                 corner_facet(names[1],names[2],bits[1]),parts[2][1])
        corners = tuple((4,)*4 if len(s)==3 else () for s in path)
        return ids[path,words,corners]

    result = set()
    for states in product('NPWC',repeat=len(visible)):
        panels = dict(zip(visible,states))
        seats = [j for j,s in panels.items() if s in 'WC']
        collapsed = [j for j,s in panels.items() if s=='P']
        if any(bounds[a]&bounds[b] for a,b in combinations(seats,2)):
            continue
        protected = {e for j in seats for e in bounds[j]}
        forced = {e for j in collapsed for e in bounds[j]}
        if forced&protected:
            continue
        free = sorted(accessible-(protected|forced))
        for bits in product((False,True),repeat=len(free)):
            chosen = forced|{e for e,bit in zip(free,bits) if bit}
            names = tuple(panels[j] if panels[j]!='N' else ('D' if e in chosen else 'U')
                          for e,j in positions)
            thirds = tuple(e in chosen for e in crossing_edges)
            assignments = tuple(strip(names[3*i:3*i+3],thirds[2*i:2*i+2]) for i in range(3))
            rim = tuple(i for i,_ in assignments)
            if rim not in admissible_rims:
                assert tuple(data['orientations'][i-1]['reverse_id'] for i in reversed(rim)) in admissible_rims
                continue
            bridges = tuple(crossing_facet(names[k],names[(k+1)%9],k!=8) for k in (2,5,8))
            result.add((assignments,bridges))
    return result


def joined_layers(data):
    """Reassemble *all* solutions of the existing two-port and three-bridge test."""
    record = data['joined_rims']
    bridges,valid_ports = defaultdict(set),defaultdict(set)
    for row in record['allowed_bridges']:
        middle = tuple(row['middle'])
        i,j = row['ends']
        for option in row['word_options']:
            for a,b in option['allowed_contact_pairs']:
                l,r = tuple(a),tuple(b)
                bridges[middle,(i,l),(j,r)].add(tuple(option['word']))
                valid_ports[i].add(l)
                valid_ports[j].add(r)
    moves = defaultdict(list)
    for arc,sigs in zip(data['orientations'],record['assignment_end_signatures']):
        assert sigs['arc']==arc['id']
        for ix,(row,(i,j)) in enumerate(zip(arc['assignments'],sigs['ends_by_assignment']),1):
            walk = row['open_walk']
            if walk['parametric_family']:
                # No bridge can present the required label at the left port.
                p = walk['parametric_family']['terminal_labels'][0]
                assert all(a!=p for a,_ in valid_ports[i])
            for a,b in walk['end_contacts']:
                if a is not None and b is not None:
                    moves[arc['id']].append((ix,(i,tuple(a)),(j,tuple(b))))

    @cache
    def following(arc,previous,middle):
        return [s for s in moves[arc] if (middle,previous,s[1]) in bridges]

    result = set()
    for row in record['admitted_rims']:
        ia,ib,ic = row['rim']
        for a in moves[ia]:
            for b in following(ib,a[2],(6,6)):
                for c in following(ic,b[2],(6,6)):
                    z = bridges.get(((3,),c[2],a[1]))
                    if not z:
                        continue
                    x,y = bridges[(6,6),a[2],b[1]],bridges[(6,6),b[2],c[1]]
                    key = ((ia,a[0]),(ib,b[0]),(ic,c[0]))
                    result.update((key,opts) for opts in product(x,y,z))
    return result


def reflect_layer(layer,reflections):
    strips,bridges = layer
    reflected = tuple(reflections[s] for s in reversed(strips))
    words = tuple(tuple(w[(m-1-i)%len(w)] for i in range(len(w)))
                  for w,m in ((bridges[1],4),(bridges[0],4),(bridges[2],3)))
    return reflected,words


def census():
    data = json.loads((ROOT/'output/parquet-rim10-arc-table.json').read_text())
    ids,reflections = read_assignments(data)
    joined = joined_layers(data)
    realized = family_layers(data,ids)
    assert joined==realized
    assert {strip for strips,_ in joined for strip in strips} == set(ids.values())
    by_rim = defaultdict(list)
    for row in joined:
        rim = tuple(i for i,_ in row[0])
        by_rim[rim].append(row)
    counts = Counter()
    rows = []
    for rim,layers in sorted(by_rim.items()):
        mirror = tuple(data['orientations'][i-1]['reverse_id'] for i in reversed(rim))
        fixed = sum(reflect_layer(row,reflections)==row for row in layers)
        if rim==mirror:
            assert all(reflect_layer(row,reflections) in joined for row in layers)
            count,remainder = divmod(len(layers)+fixed,2)
            assert not remainder
        else:
            assert fixed==0
            count = len(layers)
        key = 'quadrivalent' if any(any(len(p)==3 for p in data['orientations'][i-1]['path']) for i in rim) else 'trivalent'
        counts[key] += count
        rows.append({'rim':rim,'assignments_in_fixed_rim_orientation':len(layers),
                     'reflection_symmetric_rim':rim==mirror,'fixed_assignments':fixed,'up_to_reflection':count})
    return {'all_individual_strip_assignments':len(ids),'angular_rims':len(rows),
            'fixed_rim_orientation_layers':len(joined),'layers_up_to_reflection':sum(counts.values()),
            'layers_by_rim_vertex_degrees':dict(counts),'rims':rows}


if __name__=='__main__':
    print(json.dumps(census(),indent=2))

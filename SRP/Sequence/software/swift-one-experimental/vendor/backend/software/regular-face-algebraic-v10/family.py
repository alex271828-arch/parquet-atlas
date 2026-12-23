"""Recognize two five-pentagon rings, an alternating belt, and two pole fans."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE/'ring'))
sys.path.append(str(HERE/'distances'))
from ring import rings
from docking import read_belt


def cyclic_order(order, target):
    return any(order == side[i:]+side[:i] for side in (target,target[::-1]) for i in range(len(side)))


def recognize(faces):
    """Return a complete incidence partition, or None for the general backend."""
    if len(faces) != 60:
        return None
    cycles = rings(faces)
    if len(cycles) != 2:
        return None
    ring_vertices = [set(v for row in cycle['vertices'] for v in row) for cycle in cycles]
    if any(len(labels) != 20 for labels in ring_vertices) or ring_vertices[0] & ring_vertices[1]:
        return None
    unused = set(v for f in faces for v in f)-set.union(*ring_vertices)
    if len(unused) != 2:
        return None
    tri_ids = {frozenset(f): i for i,f in enumerate(faces) if len(f)==3}
    covered = []
    for cycle in cycles:
        rows = cycle['vertices']
        inner = [row[1] for row in rows]
        outer = [v for row in rows for v in (row[4],row[3])]
        caps = [(p,[tri_ids.get(frozenset((p,a,b))) for a,b in zip(inner,inner[1:]+inner[:1])]) for p in unused]
        caps = [(p,ids) for p,ids in caps if None not in ids]
        if len(caps)!=1:
            return None
        pole,fan = caps[0]
        bridges = [tri_ids[frozenset((row[2],row[i],nxt[j]))] for row,nxt in zip(rows,rows[1:]+rows[:1])
                   for i,j in ((1,1),(3,4))]
        cycle.update(inner=inner,outer=outer,pole=pole,fan_faces=fan,bridge_faces=bridges)
        covered.extend(cycle['panels']+fan+bridges)
    if cycles[0]['pole']==cycles[1]['pole']:
        return None
    try:
        belt=read_belt(faces,cycles[0]['outer'],set(cycles[1]['outer']))
    except ValueError:
        return None
    if not cyclic_order(belt['second_order'],cycles[1]['outer']):
        return None
    covered.extend(belt['triangle_indices'])
    if sorted(covered) != list(range(len(faces))):
        return None
    return dict(rings=cycles,belt=belt,vertices=42,faces_accounted_for=len(covered))

"""Compare a labeled diagonal across complete charts on two regular-panel stars."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic

import numpy as np

from . import competition


def shared_diagonals(faces, candidates, generic):
    """For a star, e·x=α and e·f=β fix the two polar angles about e."""
    uses = defaultdict(list)
    for i in sorted(generic):
        plan = candidates[i]['construction']
        # The diagonal belongs to the seed. A truncated extension still
        # covers this seed for every admissible whole-body realization.
        seed = plan['coordinates']
        for axis, star in enumerate(seed['stars']):
            # f,x are unit neighbors of o.  |f-x|² = 2(1-αβ-sin(A)sin(B)cos θ).
            pair = tuple(sorted((star['f'], star['x'])))
            sizes = tuple(sorted((len(faces[seed['base']]), len(faces[star['side']]))))
            uses[pair, sizes].append((i, axis))
    return {key: value for key, value in uses.items() if len({i for i, _ in value}) >= 2}


def cosine_ranges(rows, depth, axis):
    """Cover cos θ on every input rectangle; the chart seams occur in both patches."""
    denominator = 1 << depth
    intervals = []
    for chart in (0, 1):
        cells = rows[rows[:, axis] == chart, 2 + axis].astype(np.int64)
        if not len(cells):
            continue
        lo = 2*cells - denominator
        hi = lo + 2
        near = int(np.maximum(0, np.maximum(lo, -hi)).min())
        far = int(np.maximum(np.abs(lo), np.abs(hi)).max())
        def cosine(k):
            return Fraction(denominator**2-k**2, denominator**2+k**2)
        a,b = cosine(far),cosine(near)
        intervals.append((a,b) if chart==0 else (-b,-a))
    return intervals


def separated(left, right):
    return all(b<c or d<a for a,b in left for c,d in right)


def solve(faces, candidates, generic, out, workers, *, max_depth=16, seconds=8):
    """An empty return needs a whole-chart exclusion or two disjoint projected covers."""
    equations = shared_diagonals(faces, candidates, generic)
    if not equations or seconds <= 0:
        return None
    indices = sorted({i for charts in equations.values() for i, _ in charts})
    axes = {(i, a) for uses in equations.values() for i,a in uses}
    deadline = monotonic()+seconds
    notes, ranges = {}, {}
    def publish(reason, evidence):
        receipt = out/'shared-diagonal.json'
        tmp = receipt.with_suffix('.writing')
        tmp.write_text(json.dumps(evidence, indent=2)+'\n');tmp.replace(receipt)
        return dict(route='discovered fold closures', complete=True, status='empty',
                    global_search_complete=True,accepted_count=0,realizations=[],pending=0,
                    reason=reason,evidence=['selector/shared-diagonal.json'],
                    selected_equations=([dict(kind='common squared diagonal',vertices=evidence['diagonal'])] if 'diagonal' in evidence else []))
    for depth in sorted({min(max_depth,d) for d in (6,9,12,15,18)}):
        for i in indices:
            budget = deadline-monotonic()
            if budget<=0:
                return None
            fn, ident = generic[i]
            directory = out/f'candidate-{i}'
            state = competition.run(fn,directory,ident,depth,workers,budget)
            file = directory/state['frontier']
            if sha256(file.read_bytes()).hexdigest()!=state['sha256']:
                raise ValueError('Changed shared-panel frontier')
            with np.load(file,allow_pickle=False) as data:
                rows=data['rows']
            plan=candidates[i]['construction']
            notes[i] = dict(candidate=i,identity=ident,depth=state['depth'],
                            reached_vertices=len(plan['reached_vertices']),
                            reached_lift_limit=plan['reached_lift_limit'],
                            cells=len(rows),frontier=file.relative_to(out).as_posix(),
                            frontier_sha256=state['sha256'])
            if state['complete']:
                return publish('A complete shared-panel domain is empty.', dict(charts=[notes[i]]))
            for chart,axis in axes:
                if chart==i:
                    ranges[i,axis]=cosine_ranges(rows,state['depth'],axis)
            for (pair,sizes), uses in equations.items():
                for u,v in combinations(uses,2):
                    if u[0]==v[0] or u not in ranges or v not in ranges:
                        continue
                    if separated(ranges[u], ranges[v]):
                        charts = [dict(notes[c],axis=axis,cosine_ranges=[[str(x),str(y)] for x,y in ranges[c,axis]])
                                  for c,axis in (u,v)]
                        return publish('Two complete charts force disjoint ranges for the same labeled diagonal.',
                                       dict(diagonal=list(pair),sector_face_sizes=list(sizes),charts=charts,
                                            criterion='g=αβ+sin(A)sin(B)cos θ; distance²=2−2g. All cosine intervals are closed.'))
    return None

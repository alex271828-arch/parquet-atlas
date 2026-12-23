"""Optional necessary exclusion by a fixed-equilateral-triangle circle.

For a unit three-sphere placement x about a,b,c, forget only x--c during
construction. If the ORIGINAL chords make a,b,w equilateral, every possible x
is covered by m+cos(theta)*(w-m)+sin(theta)*((b-a)cross(w-a)), m=(a+b)/2.
The two radial vectors have constant length sqrt(3)/2. Every original chord,
including x--c, is still checked. Every later sphere sign is retained.

Only exhaustion of both auxiliary charts excludes an input prefix. Budgets,
unknown arithmetic and failures retain it. No Jet/AD object is used. Optional
ancestor scheduling recomputes the larger prefix before proving anything;
successful facts are reused only for contained coordinate boxes. Failed
ancestor attempts merely suppress repeated optional work.
"""
from collections import Counter, OrderedDict
from itertools import combinations
import hashlib
import json
import math
import time

from flint import arb, ctx
from proper_piece_interval import ProperPiece, Empty, Undecided, add, sub, scale, cross, norm


class WorkLimit(Exception):
    pass


class FixedTriangleCircle:
    def __init__(self, model, *, epsilon='0.01', cache_entries=16, failed_entries=256):
        self.model = model
        self.epsilon = str(epsilon)
        if not arb(self.epsilon) > 0:
            raise ValueError('A positive scheduling threshold is required')
        self.cache_entries = max(0, int(cache_entries))
        self.failed_entries = max(0, int(failed_entries))
        self.cache = []
        self.attempted = OrderedDict()
        self.input_key = self._input_key()
        # Exact combinatorial unit edges, never radius.contains(1).
        self.units = {tuple(sorted((a,b))) for f in model.faces for a,b in zip(f,f[1:]+f[:1])}
        placed = set(model.seed) | {f['target'] for f in model.frames}
        self.schemes = {}
        self.deterministic_prefix = {}
        deterministic = True
        for stage, step in enumerate(model.steps):
            schemes = []
            anchors = step.get('anchors', ())
            if step['kind'] == 'sphere' and len(set(anchors)) == 3:
                target = step['vertex']
                if all(self.unit(target,a) for a in anchors):
                    for near in combinations(sorted(anchors), 2):
                        other = next(a for a in anchors if a not in near)
                        for kept in near:
                            for witness in sorted(placed-set(anchors)-{target}):
                                if all(self.unit(a,b) for a,b in ((other,kept),(other,witness),(kept,witness))):
                                    schemes.append(dict(target=target,near_pair=list(near),
                                        other=other,kept=kept,witness=witness))
            if schemes:self.schemes[stage] = schemes
            self.deterministic_prefix[stage] = deterministic
            deterministic &= step['kind'] in ('panel','proper_star')
            if step['kind'] == 'panel':placed.update(model.faces[step['face']])
            elif 'vertex' in step:placed.add(step['vertex'])

    def _input_key(self):
        data = dict(faces=self.model.faces, extension_faces=self.model.extension_faces,
                    selected=self.model.selected, steps=self.model.steps, precision=self.model.precision)
        return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()

    def unit(self, a, b):
        return tuple(sorted((a,b))) in self.units

    @staticmethod
    def contained(outer, inner):
        return (set(outer) <= set(inner) and all(
            len(inner[v]) == 3 and all(a.contains(b) for a,b in zip(q,inner[v]))
            for v,q in outer.items()))

    def cached(self, points, stage):
        return next((entry for entry in self.cache if entry['stage'] == stage
                     and self.contained(entry['points'],points)), None)

    def trigger(self, points, stage):
        epsilon2 = arb(self.epsilon)*arb(self.epsilon)
        for scheme in self.schemes.get(stage, ()):
            required = set(scheme['near_pair']) | {scheme['other'],scheme['kept'],scheme['witness']}
            if not required <= set(points):continue
            if any(len(points[v]) != 3 or any(not q.is_finite() for q in points[v]) for v in required):continue
            a,b = scheme['near_pair']; distance2 = norm(sub(points[a],points[b]))
            if distance2.is_finite() and distance2.upper() <= epsilon2.lower():
                return scheme
        return None

    def _angle_cell(self, points, stage, scheme, chart, lo, hi, check_work, stats):
        check_work()
        model = self.model
        try:
            co,si = ProperPiece.trig(arb(lo).union(arb(hi)),chart)
            a,b,w = (points[scheme[k]] for k in ('other','kept','witness'))
            middle = scale(add(a,b),arb(1)/2)
            point = add(middle,add(scale(sub(w,middle),co),scale(cross(sub(b,a),sub(w,a)),si)))
            placed,_ = ProperPiece._merge(model,points,{scheme['target']:point})
            ProperPiece.check(model,placed)
        except Empty:return True
        except Undecided:return False
        queue = [(stage+1,placed)]
        while queue:
            check_work()
            current,known = queue.pop()
            stats['tail_nodes'] += 1
            if current == len(model.steps):return False
            try:
                # Bypass SignedPiece._action: neither the replaced sphere's
                # sign nor ANY later sign is restricted in this relaxation.
                children = ProperPiece._action(model,known,model.steps[current])
            except Empty:continue
            except Undecided:return False
            for child,sign,uncertain in children:
                try:
                    merged,_ = ProperPiece._merge(model,known,child)
                    ProperPiece.check(model,merged)
                    queue.append((current+1,merged))
                except Empty:continue
                except Undecided:return False
        return True

    def exclude(self, points, stage, *, seconds=1., max_cells=1024, max_depth=12,
                max_tail_nodes=8192, should_stop=None):
        """Exclude a supplied prefix only after covering both full circles."""
        if seconds < 0 or min(max_cells,max_depth,max_tail_nodes) < 0:
            raise ValueError('Nonnegative work limits required')
        started = time.monotonic(); stats = Counter(); deadline = started+seconds
        def result(excluded, reason, **extra):
            return dict(excluded=excluded, reason=reason, seconds=time.monotonic()-started,
                        **dict(stats), **extra)
        def check_work():
            if should_stop is not None and should_stop():raise WorkLimit('stop requested')
            if time.monotonic() >= deadline:raise WorkLimit('time budget')
            if stats['tail_nodes'] >= max_tail_nodes:raise WorkLimit('tail budget')
        with ctx.workprec(self.model.precision):
            try:
                if self._input_key() != self.input_key:return result(False,'changed input or construction')
                if self.cached(points,stage) is not None:
                    return result(True,'contained in proved prefix exclusion',cache_hit=True)
                scheme = self.trigger(points,stage)
                if scheme is None:return result(False,'no eligible near-pair fixed triangle',triggered=False)
                queue = [(-1,-1.,1.,0),(1,-1.,1.,0)]
                while queue:
                    check_work()
                    if stats['angle_cells'] >= max_cells:raise WorkLimit('circle cell budget')
                    chart,lo,hi,depth = queue.pop(); stats['angle_cells'] += 1
                    stats['maximum_aux_depth'] = max(stats['maximum_aux_depth'],depth)
                    if self._angle_cell(points,stage,scheme,chart,lo,hi,check_work,stats):continue
                    if depth >= max_depth:
                        return result(False,'unresolved auxiliary interval',triggered=True,scheme=scheme)
                    middle = (lo+hi)/2
                    if not lo < middle < hi:return result(False,'auxiliary float limit',triggered=True)
                    queue.extend([(chart,lo,middle,depth+1),(chart,middle,hi,depth+1)])
                if self.cache_entries:
                    self.cache.append(dict(stage=stage,points={v:tuple(q) for v,q in points.items()},scheme=scheme))
                    del self.cache[:-self.cache_entries]
                return result(True,'both auxiliary charts exhausted',triggered=True,scheme=scheme,
                              cache_hit=False,full_circle_covered=True,all_later_signs_retained=True)
            except WorkLimit as exc:return result(False,str(exc),triggered=True)
            except Exception as exc:
                # An optional contractor failure cannot reject a configuration.
                # KeyboardInterrupt/SystemExit intentionally propagate so the
                # caller's ordinary checkpoint/stop machinery retains its cell.
                return result(False,'inconclusive '+type(exc).__name__,triggered=True)

    def prefix(self, domain, stage):
        """Recompute a deterministic prefix on the supplied parameter box."""
        if not self.deterministic_prefix.get(stage):raise Undecided('branched prefix')
        model = self.model; points = dict(model.seed)
        t = [arb(domain['bounds'][2*i]).union(arb(domain['bounds'][2*i+1])) for i in range(2)]
        for i,frame in enumerate(model.frames):
            co,si = ProperPiece.trig(t[i],domain['charts'][i])
            point = add(frame['center'],scale(add(scale(frame['radial'],co),scale(frame['normal'],si)),frame['radius']))
            points,_ = ProperPiece._merge(model,points,{frame['target']:point})
            ProperPiece.check(model,points)
        for current in range(stage):
            children = ProperPiece._action(model,points,model.steps[current])
            if len(children) != 1:raise Undecided('nonunique prefix action')
            points,_ = ProperPiece._merge(model,points,children[0][0])
            for axis,chart,block in model.univariate.get(current,()):
                if chart != domain['charts'][axis]:continue
                ranges = {v:q for v,q in block.ranges(t[axis]).items() if v in points}
                points,_ = ProperPiece._merge(model,points,ranges)
            ProperPiece.check(model,points)
        return points

    @staticmethod
    def ancestor(bounds, levels=3):
        """Containing dyadic ancestor; endpoint containment is checked."""
        out = []
        for i in (0,2):
            lo,hi = bounds[i:i+2]
            if not -1 <= lo <= hi <= 1:raise ValueError('Parameter interval outside charts')
            width = hi-lo
            if width == 0:width = max(bounds[1]-bounds[0],bounds[3]-bounds[2],2.**-40)
            size = 2.**math.ceil(math.log2(width))
            while size < 2:
                left = -1+math.floor((lo+1)/size)*size
                right = left+size
                if left <= lo <= hi <= right:break
                size *= 2
            size = min(2.,size*2**max(0,levels))
            while True:
                left = -1+math.floor((lo+1)/size)*size
                right = min(1.,left+size); left=max(-1.,left)
                if left <= lo <= hi <= right:break
                size = min(2.,size*2)
            out.extend([left,right])
        return out

    def exclude_domain(self, domain, stage, *, points=None, ancestor_levels=3, **limits):
        """Bound optional cost by attempting each recomputed ancestor once."""
        started = time.monotonic()
        def unchanged(reason):return dict(excluded=False,reason=reason,seconds=time.monotonic()-started)
        if self._input_key() != self.input_key:return unchanged('changed input or construction')
        if stage not in self.schemes or not self.deterministic_prefix.get(stage):
            return unchanged('no eligible deterministic prefix')
        with ctx.workprec(self.model.precision):
            try:
                query = self.prefix(domain,stage) if points is None else points
                if self.cached(query,stage) is not None:
                    return dict(excluded=True,reason='contained in proved prefix exclusion',cache_hit=True,
                                seconds=time.monotonic()-started)
                if self.trigger(query,stage) is None:return unchanged('near-pair threshold not established')
                ancestor = dict(charts=list(domain['charts']),bounds=self.ancestor(domain['bounds'],ancestor_levels))
                assert all(ancestor['bounds'][i] <= domain['bounds'][i] <= domain['bounds'][i+1]
                           <= ancestor['bounds'][i+1] for i in (0,2))
                key = (stage,tuple(ancestor['charts']),tuple(ancestor['bounds']))
                if key in self.attempted:return unchanged('ancestor optional attempt already made')
                broader = self.prefix(ancestor,stage)
                answer = self.exclude(broader,stage,**limits)
                if self.failed_entries:
                    self.attempted[key] = True
                    while len(self.attempted)>self.failed_entries:self.attempted.popitem(last=False)
                # Success applies to the recomputed ancestor, not a broadened
                # small-cell fact. The explicit parameter containment above
                # gives the current query all of that ancestor's constraints.
                return answer|dict(ancestor=ancestor,ancestor_recomputed=True,
                                   seconds=time.monotonic()-started)
            except Empty:return unchanged('prefix excluded by ordinary checks')
            except Exception as exc:return unchanged('inconclusive '+type(exc).__name__)

"""Use existing supporting-facet and radial certificates before general LPs.

Every accepted pose first passes exact complete face-chord and coincidence
checks. A successful inherited geometry certificate is reused with a complete
exact metric bank; uncertain cases retain the inherited closed-kernel fallback.
"""
from itertools import combinations
from time import monotonic
import runtime
from trivalent_geometry import strict_support, strict_radial, classify_pose as legacy_classify
import geometry_pruning
import contact_pruning
import geometry_linear


def _body(points,geometry,distance_cache=None):
    """The inherited complete classifier's exact distance cache and bank shape."""
    order=sorted(points);xyz={v:[x.text() for x in points[v]] for v in order}
    squares,distances=distance_cache if distance_cache is not None else ({},{})
    def distance(a,b):
        parts=[]
        for i in range(3):
            key=tuple(sorted((xyz[a][i],xyz[b][i])))
            if key not in squares:
                difference=points[a][i]-points[b][i]
                squares[key]=difference*difference
            parts.append(squares[key])
        key=tuple(sorted(x.text() for x in parts))
        if key not in distances: distances[key]=sum(parts).text()
        return distances[key]
    return dict(vertex_order=order,coordinates_exact=[xyz[v] for v in order],
                squared_distances_exact=[distance(a,b) for a,b in combinations(order,2)],geometry=geometry)


def classify_pose(faces,points,deadline=None,profile=None):
    began=monotonic()
    def finish(verdict,info,route):
        if profile is not None: profile.update(route=route,seconds=monotonic()-began)
        return verdict,info
    def expired(): return deadline is not None and monotonic()>=deadline
    if set(points)!=set(v for face in faces for v in face):
        return finish('open',dict(reason='Incomplete vertex placement'),'incomplete')
    if expired(): return finish('open',dict(reason='Geometry allowance exhausted'),'allowance')
    checked=monotonic()
    try: runtime._check(faces,points)
    except runtime.Excluded as error:
        return finish('excluded',dict(reason='incorrect metric placement',detail=str(error)),'exact metric exclusion')
    if profile is not None: profile['metric_check_seconds']=monotonic()-checked
    for certificate,name,key in ((strict_support,'supporting facets','support_probe_seconds'),
                                 (strict_radial,'strict kernel and radial winding','radial_probe_seconds')):
        if expired(): return finish('open',dict(reason='Geometry allowance exhausted'),'allowance')
        probe=monotonic();geometry=certificate(faces,points)
        if profile is not None: profile[key]=monotonic()-probe
        if geometry is not None:
            built=monotonic();body=_body(points,geometry)
            if profile is not None: profile['metric_bank_seconds']=monotonic()-built
            return finish('admissible',body,name+' with full exact metric validation')
    for rule in (geometry_pruning.exclude_transverse_crossing,contact_pruning.exclude_coplanar_contact):
        allowance=.2 if deadline is None else min(.2,deadline-monotonic())
        if allowance<=0: return finish('open',dict(reason='Geometry allowance exhausted'),'allowance')
        decision=rule(faces,points,seconds=allowance)
        if decision['excluded']: return finish('excluded',decision,rule.__name__)
    if expired(): return finish('open',dict(reason='Geometry allowance exhausted'),'allowance')
    allowance=5 if deadline is None else min(5,deadline-monotonic())
    probe=monotonic();decision=geometry_linear.certify_geometry(faces,points,seconds=allowance)
    if profile is not None: profile['linear_geometry_seconds']=monotonic()-probe
    if decision.get('excluded'): return finish('excluded',decision,'verified linear geometry exclusion')
    if decision['certified']:
        built=monotonic();body=_body(points,decision['geometry'])
        if profile is not None: profile['metric_bank_seconds']=monotonic()-built
        return finish('admissible',body,'verified linear geometry with full exact metric validation')
    verdict,info=legacy_classify(faces,points,deadline)
    return finish(verdict,info,'inherited exact geometry fallback')

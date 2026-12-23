"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import sympy as S
from .arithmetic import chord_squared, polygon_coefficients, Undecided, encode_scalar


def boundary_options(faces, ids):
    selected = set(ids)
    incidence = defaultdict(list)
    for i,f in enumerate(faces):
        for v in f:
            incidence[v].append(i)
    options = []
    for v,incident in incidence.items():
        present = [i for i in incident if i in selected]
        missing = [i for i in incident if i not in selected]
        if not present or not missing:
            continue
        full, current = {}, {}
        for fi in incident:
            f = faces[fi]
            j = f.index(v)
            assert f[j-1] not in full
            full[f[j-1]] = (f[(j+1)%len(f)],fi)
            if fi in selected:
                current[f[j-1]] = full[f[j-1]]
        starts = sorted(set(current)-{x[0] for x in current.values()})
        fans = []
        for start in starts:
            x, fan_ids = start, []
            while x in current:
                x,fi = current[x]
                fan_ids.append(fi)
            fans.append(dict(start=start,end=x,faces=fan_ids,
                angle=sum((Fraction(len(faces[i])-2,len(faces[i])) for i in fan_ids),Fraction())))
        assert sum(len(f['faces']) for f in fans) == len(present)
        gaps = []
        for fan in fans:
            start = x = fan['end']
            fi_list = []
            while x not in current:
                x,fi = full[x]
                assert fi not in selected and fi not in fi_list
                fi_list.append(fi)
            gaps.append(dict(start=start,end=x,faces=fi_list))
        assert sorted(i for gap in gaps for i in gap['faces']) == sorted(missing)
        options.append(dict(vertex=v,angle=max(f['angle'] for f in fans),
                            gaps=gaps,missing_faces=sorted(missing)))
    return sorted(options,key=lambda r:(-r['angle'],r['vertex']))



def metric_facts(faces, ids):
    facts = {}
    for fi in ids:
        f = faces[fi]
        for a,b in combinations(range(len(f)),2):
            facts[tuple(sorted((f[a],f[b])))] = chord_squared(len(f),b-a)
    return facts



def known_distance(points,u,v,wanted,facts,arithmetic):
    key = tuple(sorted((u,v)))
    if key in facts:
        return arithmetic.equal(facts[key],wanted)
    d = arithmetic.sub(points[u],points[v])
    return arithmetic.equal(arithmetic.dot(d,d),wanted)



def add_face(points, faces, fi, pivot, facts, arithmetic):
    a = arithmetic
    f = faces[fi]
    j = f.index(pivot)
    f = f[j:]+f[:j]
    pred,succ = f[-1],f[1]
    if pred not in points or succ not in points:
        raise Undecided('Face corner is not fixed')
    for u,v,wanted in [(pivot,pred,S.Integer(1)),(pivot,succ,S.Integer(1)),
                       (pred,succ,chord_squared(len(f),2))]:
        if not known_distance(points,u,v,wanted,facts,a):
            d = a.sub(points[u],points[v])
            return None,dict(reason='incompatible fixed face distance',face=fi,vertices=[u,v],
                actual_squared_distance_exact=encode_scalar(a.dot(d,d)),required_exact=encode_scalar(wanted))
    origin = points[pivot]
    av,bv = a.sub(points[pred],origin),a.sub(points[succ],origin)
    q = dict(points)
    for label,(ca,cb) in zip(f[1:-1],polygon_coefficients(len(f))):
        if label == succ:
            continue
        xyz = tuple(a.linear_combination((1,o),(ca,x),(cb,y)) for o,x,y in zip(origin,av,bv))
        if label in q and not a.equal_vectors(q[label],xyz):
            return None,dict(reason='incompatible repeated target vertex',face=fi,vertex=label)
        q[label] = xyz
    return q,None



def _gap(points,faces,pivot,gap,facts,arithmetic):
    a = arithmetic
    fs = gap['faces']
    if len(fs) == 1:
        q,error = add_face(points,faces,fs[0],pivot,facts,a)
        return dict(status='finite',poses=[] if q is None else [('u',q)],
                    failures=[] if error is None else [error])
    # Even a long gap is unique when all its corners are already fixed.
    if all(faces[i][faces[i].index(pivot)-1] in points and
           faces[i][(faces[i].index(pivot)+1)%len(faces[i])] in points for i in fs):
        q = points
        for fi in fs:
            q,error = add_face(q,faces,fi,pivot,facts,a)
            if error:
                return dict(status='finite',poses=[],failures=[error])
        return dict(status='finite',poses=[('u',q)],failures=[])
    if len(fs) != 2:
        return dict(status='nonfinite_local_chart')
    first,second = fs
    f = faces[first]
    shared = f[(f.index(pivot)+1)%len(f)]
    f2 = faces[second]
    assert f2[f2.index(pivot)-1] == shared
    if shared in points:
        q,error = add_face(points,faces,first,pivot,facts,a)
        if error:
            return dict(status='finite',poses=[],failures=[error])
        q,error = add_face(q,faces,second,pivot,facts,a)
        return dict(status='finite',poses=[] if q is None else [('u',q)],
                    failures=[] if error is None else [error])
    av,bv = a.sub(points[gap['start']],points[pivot]),a.sub(points[gap['end']],points[pivot])
    t = a.dot(av,bv)
    den = a.linear_combination((1,1),(-1,a.multiply(t,t)))
    ca,cb = -S.cos(2*S.pi/len(faces[first])),-S.cos(2*S.pi/len(faces[second]))
    if a.sign(den) == 0:
        compatible = a.equal(ca,cb) if a.equal(t,1) else a.equal(ca,-cb)
        return dict(status='nonfinite_local_chart') if compatible else dict(
            status='finite',poses=[],failures=[dict(reason='incompatible parallel endpoint rays')])
    if a.sign(den) < 0:
        raise ArithmeticError('Negative Gram determinant for two exact unit rays')
    delta = a.linear_combination((1,den),(-1,a.multiply(ca,ca)),
                                (-1,a.multiply(cb,cb)),(2,a.multiply(t,ca,cb)))
    ds = a.sign(delta)
    detail = dict(denominator_exact=encode_scalar(den),discriminant_exact=encode_scalar(delta))
    if ds < 0:
        return dict(status='finite',poses=[],failures=[dict(reason='negative discriminant',**detail)])
    root = a.sqrt(delta) if ds else a.simplify(0)
    coefficient_a = a.linear_combination((1,ca),(-1,a.multiply(t,cb)))
    coefficient_b = a.linear_combination((1,cb),(-1,a.multiply(t,ca)))
    u0 = tuple(a.divide(a.linear_combination((x,coefficient_a),(y,coefficient_b)),den) for x,y in zip(av,bv))
    shift = tuple(a.divide(a.multiply(x,root),den) for x in a.cross(av,bv))
    result,failures = [],[]
    for sg in [-1,1] if ds else [0]:
        q = dict(points)
        ray = tuple(a.linear_combination((1,x),(sg,y)) for x,y in zip(u0,shift))
        q[shared] = tuple(a.linear_combination((1,o),(1,x)) for o,x in zip(points[pivot],ray))
        # These are exact consequences of the two-plane/unit-sphere formula.
        # They are not inferred from small numerical residuals.
        local_facts = dict(facts)
        local_facts[tuple(sorted((pivot,shared)))] = S.Integer(1)
        local_facts[tuple(sorted((gap['start'],shared)))] = chord_squared(len(faces[first]),2)
        local_facts[tuple(sorted((gap['end'],shared)))] = chord_squared(len(faces[second]),2)
        for fi in fs:
            q,error = add_face(q,faces,fi,pivot,local_facts,a)
            if error:
                failures.append(dict(radical_sign=sg,**error))
                break
        if q is not None:
            result.append(('p' if sg>0 else 'm' if sg<0 else 't',q))
    return dict(status='finite',poses=result,failures=failures,construction=detail)



def finite_vertex(points,faces,ids,option,arithmetic):
    from .arithmetic import arithmetic_for
    arithmetic=arithmetic_for(points,arithmetic)
    facts = metric_facts(faces,ids)
    states = [('',points)]
    failures,details = [],[]
    for gap in option['gaps']:
        children = []
        for path,p in states:
            result = _gap(p,faces,option['vertex'],gap,facts,arithmetic)
            if result['status'] != 'finite':
                return result
            failures.extend(result['failures'])
            details.append(result.get('construction',{}))
            children.extend((path+suffix,q) for suffix,q in result['poses'])
        states = children
        if not states:
            break
        facts.update(metric_facts(faces,gap['faces']))
    return dict(status='finite',complete=True,poses=[dict(id=path or 'u',points=p) for path,p in states],
                failures=failures,face_indices=sorted(set(ids)|set(option['missing_faces'])),
                pivot=option['vertex'],fan_angle_over_pi=str(option['angle']),
                construction=details,method='finite prescribed vertex star')


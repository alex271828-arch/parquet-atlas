"""Finite prescribed-star augmentation, trying every vertex before FM."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import time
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
        if label in q and not all(a.equal(x,y) for x,y in zip(q[label],xyz)):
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
    root = a.simplify(S.Pow(delta,S.Rational(1,2),evaluate=False)) if ds else S.Integer(0)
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


def augment(points,faces,ids,arithmetic,algebra_seconds=None,progress=None):
    """Try complete regional proofs before general component assembly."""
    from .optional_work import budget_scope
    with budget_scope():
        return _augment(points,faces,ids,arithmetic,algebra_seconds,progress)


def _augment(points,faces,ids,arithmetic,algebra_seconds=None,progress=None):
    options = boundary_options(faces,ids)
    if not options:
        if set(ids) == set(range(len(faces))):
            return dict(status='closed')
        raise Undecided('Disconnected selected component has no boundary vertex')
    unknowns = []
    for option in options:
        try:
            result = finite_vertex(points,faces,ids,option,arithmetic)
        except Undecided as error:
            unknowns.append(dict(vertex=option['vertex'],reason=str(error)))
            continue
        if result['status'] == 'finite':
            result['hotter_vertices_skipped'] = [x['vertex'] for x in options if
                (-x['angle'],x['vertex']) < (-option['angle'],option['vertex'])]
            return result
    # Belt regions rank complete anchored constructions; no rigidity or
    # exclusion is inferred from a belt count or overlap. This optional worker
    # shares its hard allowance with every later regional attempt below.
    from .optional_work import bounded_call, budget_available
    from .result_contracts import require_complete
    regional = bounded_call('belt',points,faces,ids,arithmetic,progress)
    if regional is not None:
        require_complete(regional, 'High-priority belt/island continuation')
        if regional['status'] == 'empty':
            regional = dict(regional,status='finite')
        regional['continuation_attempts'] = [dict(
            method=regional.get('method','belt/island continuation'),
            status=regional['status'],regional_growth=True)]
        regional['local_strategy'] = 'Direct finite vertices; bounded belt/island closure'
        return regional
    # This proof pass retains the original parent unless every placement in a
    # complete one-circle bank, including its direct-growth descendants, is
    # excluded. Implicit-root coordinates stay inside the bounded worker.
    from .dependent_circle import prove_empty
    from .optional_work import run_optional, remaining_seconds, _progress
    if budget_available():
        allowance = remaining_seconds()
        if progress:
            progress('dependent one-circle search',faces=len(ids),vertices=len(points),
                     allowance_seconds=allowance)
        from .optional_race import run_empty_race
        regional = run_empty_race(prove_empty, (points,faces,ids),
            kwargs=dict(progress=_progress,seconds=allowance),
            progress=progress,timeout=allowance, lanes=2)
        if regional is not None:
            require_complete(regional, 'Dependent one-circle branch exclusion')
            if regional['status'] != 'empty' or regional.get('poses') != []:
                raise Undecided('Dependent proof pass returned an unsupported frontier')
            regional = dict(regional,status='finite')
            regional['continuation_attempts'] = [dict(
                method=regional['method'],status='empty',regional_growth=True)]
            regional['local_strategy'] = 'Direct finite vertices; bounded belt/island closure; complete dependent one-circle exclusion'
            return regional
    # Optional local analysis is a choice of construction, not a branch
    # decision. No unrestricted local polynomial solve may delay reaching FM.
    # First certify ordinary spherical-chain families; anchored exceptional
    # stars receive only a shared, bounded regularity probe.
    from .spherical import analyze_gap
    analyses = []
    exceptional = []
    for option in options:
        gaps = []
        for gap in option['gaps']:
            try:
                gaps.append(analyze_gap(points,faces,option['vertex'],gap,arithmetic))
            except Undecided as error:
                gaps.append(dict(status='optional_probe_undecided',reason=str(error)))
        # Multiple gaps may share extra labels. Their separate family proofs
        # are not a proof for the combined constrained star.
        if len(gaps) == 1 and gaps[0]['status'] == 'metric_family':
            analysis = dict(vertex=option['vertex'],status='metric_family',
                            metric_only=True,gaps=gaps,dimension=gaps[0]['dimension'])
        else:
            analysis = dict(vertex=option['vertex'],status='optional_probe_undecided',gaps=gaps)
            exceptional.append((option,analysis))
        analyses.append(analysis)
    if exceptional:
        from .local_star import analyze_star
        deadline = time.monotonic()+2.0
        for option,analysis in exceptional:
            remaining = deadline-time.monotonic()
            if remaining <= 0:
                analysis['reason'] = 'Optional local analysis budget used; unchanged parent proceeds to FM'
                continue
            probe = analyze_star(points,faces,ids,option,arithmetic,max_seconds=min(1.0,remaining))
            analysis.update(status=probe['status'],anchored_analysis=probe)
    if progress:
        for analysis in analyses:
            progress('local-star analysis',vertex=analysis['vertex'],
                     status='metric_family' if analysis['status']=='metric_family' else 'deferred_to_FM',
                     dimension=analysis.get('dimension'),
                     method='spherical-chain inequalities' if analysis['status']=='metric_family' and
                         'anchored_analysis' not in analysis else 'bounded anchored-ray analysis')
    unknowns.extend(analyses)
    remaining_vertices = {v for face in faces for v in face} - set(points)
    # The old vertex algebra remains useful only for genuinely small local
    # problems. Large belts must not enter a raw coordinate Groebner solve.
    small = len(remaining_vertices) <= 3
    attempts = []
    # One continuation can try ordinary and regional component discovery.
    # Exact unchanged unsuccessful joins share evidence across both passes.
    assembly_attempts = {}
    if small:
        from .fm import extend
        if progress:
            progress('small FM relative-rigidity search',vertices=len(points),faces=len(ids))
        result = extend(faces,ids,points,progress=progress,options={'max_seconds':algebra_seconds})
        result['method'] = 'FM'
    else:
        from .assembly import extend
        if progress:
            progress('component assembly',vertices=len(points),faces=len(ids),
                     unplaced_vertices=len(remaining_vertices))
        result = extend(faces,ids,points,progress=progress,
                        options={'max_seconds':algebra_seconds},arithmetic=arithmetic,
                        regional_growth=False,attempt_ledger=assembly_attempts)
        result['method'] = 'component assembly'
    attempts.append(dict(method=result['method'],status=result['status'],
                         regional_growth=False))
    # Ordinary completion follows an unsupported bounded belt/island probe.
    # Other regional constructions share the SAME allowance; expired optional
    # work cannot be relaunched through independent component growth.
    from .result_contracts import require_complete
    if result['status'] in ('finite','empty'):
        require_complete(result, 'Ordinary augmentation continuation')
    elif result['status'] == 'undecided':
        from .circle_chain import try_circle_chain
        regional = (try_circle_chain(points,faces,ids,arithmetic,progress)
                    if budget_available() else None)
        if regional is not None:
            require_complete(regional, 'Finite regional augmentation')
            result = regional
            attempts.append(dict(method=result.get('method','anchored regional completion'),
                                 status=result['status'],regional_growth=True))
        elif not small and budget_available():
            # This is a different discovery strategy on the unchanged parent.
            # It may enlarge independent pieces by exhaustive regional banks;
            # any incomplete result remains unresolved rather than publishing
            # placements from only the earlier successful intrinsic branches.
            if progress:
                progress('component assembly with regional growth',vertices=len(points),faces=len(ids),
                         unplaced_vertices=len(remaining_vertices))
            result = extend(faces,ids,points,progress=progress,
                            options={'max_seconds':algebra_seconds},arithmetic=arithmetic,
                            regional_growth=True,attempt_ledger=assembly_attempts)
            result['method'] = 'component assembly'
            attempts.append(dict(method=result['method'],status=result['status'],
                                 regional_growth=True))
            if result['status'] in ('finite','empty'):
                require_complete(result, 'Regional component augmentation continuation')
    result['local_star_search'] = unknowns
    result['continuation_attempts'] = attempts
    result['local_strategy'] = 'Direct finite vertices; bounded belt/island closure; complete dependent one-circle exclusion; ordinary FM/component assembly with unchanged-join reuse; other bounded regional constructions only after undecided work'
    if result['status'] == 'undecided':
        result['poses'] = []
    if result['status'] == 'empty':
        result['status'] = 'finite'
    return result

"""Exact transport of a checked circle secant through regular panels.

Represent an available point as A+b*p, where p is the single moving circle
point. For a symmetric sphere's two legs x,y, prove exactly
    y-x = beta*(p-q), beta != 0,
with q an original fixed seed vertex. A checked secant for p-q then gives the
same unoriented line for y-x. The existing sphere consumer must keep both
signs and must prove a nonzero cross direction before using the replacement.
No approximate equality, quotient of labels, or existence assertion is used.
"""

SCHEMA = 'exact-panel-circle-secant-transport-v1'


def prepare(faces, hinge, seed, steps, M, *, check_deadline):
    if hinge['kind'] != 'circle':
        return []
    moving = hinge['vertex']; zero = M.A(0); one = M.A(1)
    forms = {v: (q, zero) for v, q in seed.items()}
    forms[moving] = ((zero, zero, zero), one)
    known = set(seed) | {moving}; panel_cache = {}; records = []
    for stage, step in enumerate(steps):
        check_deadline()
        if step['kind'] == 'sphere':
            for pivot in step['sphere_pivots']:
                if not pivot['symmetric']:
                    continue
                x, y = pivot['ordered'][1:]
                if x not in forms or y not in forms:
                    continue
                ax, bx = forms[x]; ay, by = forms[y]
                beta = by-bx
                if beta.sign() == 0:
                    continue
                # Compare products, rather than constructing a new quotient.
                difference = M.sub(ay, ax)
                for fixed, point in seed.items():
                    check_deadline()
                    if any(a+beta*q != zero for a,q in zip(difference,point)):
                        continue
                    records.append(dict(schema=SCHEMA, stage=stage, pair=[x,y],
                        source_point=fixed, source_circle=moving,
                        nonzero_factor=beta.text(), exact_identity_checked=True))
                    break
        if step['kind'] == 'panel':
            face = faces[step['face']]; anchors = step['anchors']
            if all(v in forms for v in anchors):
                size = len(face)
                if size not in panel_cache:
                    panel_cache[size] = M.panel(size)
                local = dict(zip(face,panel_cache[size])); a,b,c = anchors
                origin = local[a]; u = M.sub(local[b],origin); v = M.sub(local[c],origin)
                determinant = u[0]*v[1]-u[1]*v[0]
                if determinant.sign() == 0:
                    raise ValueError('Regular panel transport anchors are collinear')
                aa,ba = forms[a]; ab,bb = forms[b]; ac,bc = forms[c]
                for label in face:
                    if label in known:
                        continue
                    offset = M.sub(local[label],origin)
                    alpha = (offset[0]*v[1]-offset[1]*v[0])/determinant
                    beta = (u[0]*offset[1]-u[1]*offset[0])/determinant
                    constant = M.add(aa,M.add(M.scale(M.sub(ab,aa),alpha),M.scale(M.sub(ac,aa),beta)))
                    coefficient = ba+alpha*(bb-ba)+beta*(bc-ba)
                    forms[label] = (constant,coefficient)
            known.update(face)
        else:
            known.add(step['vertex'])
    return records

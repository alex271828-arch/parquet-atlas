"""Search the same exact admissible domain inside a numerical proposal box."""
from fractions import Fraction
from pathlib import Path
from time import monotonic

from affine_reduction import ReducedProblem
from exact import approximate, atomic_json, z
from exact_proposal import canonical_coordinates
from radial import classify


def certify_proposal(data, proposal, out_dir, seconds=30, radius=1e-5, positive_defect=False):
    out = Path(out_dir)
    out.mkdir(parents=True,exist_ok=False)
    began = monotonic()
    problem = ReducedProblem(data['faces'],positive_defect)
    result = dict(status='unproved', positive_certified=False, global_search_complete=False,
                  independent_certificate_replay=False, classification_status='provisional')
    if problem.reduction['inconsistent'] or problem.bad_defect is not None:
        result['reason'] = 'inconsistent_metric_or_scope'
    else:
        solver = z.Tactic('qfnra-nlsat').solver()
        solver.add(*problem.metric,*problem.geometry[0][1])
        points = canonical_coordinates(problem,proposal)
        delta = z.RealVal(str(Fraction(str(radius))))
        for vertex,axes in points.items():
            for coordinate,number in zip(problem.points[vertex],axes):
                center = z.RealVal(str(Fraction(float(number))))
                solver.add(coordinate >= center-delta,coordinate <= center+delta)
        active = {0}
        while True:
            left = seconds-(monotonic()-began)
            if seconds and left <= 0:
                result['reason'] = 'time_limit'; break
            solver.set(timeout=max(1,int(1000*left)) if seconds else 0)
            (out/'local.smt2').write_text(solver.to_smt2())
            answer = solver.check()
            if answer != z.sat:
                result['reason'] = solver.reason_unknown() if answer == z.unknown else 'no_admissible_pose_in_box'
                break
            model = solver.model()
            if not all(z.is_true(model.eval(row,model_completion=True)) for row in solver.assertions()):
                raise ArithmeticError('Localized exact model fails an asserted condition')
            concrete = {v:[model.eval(x,model_completion=True) for x in row] for v,row in problem.points.items()}
            failure, proof = classify(concrete,problem.faces)
            if failure is None:
                result.update(status='admissible',positive_certified=True,
                              coordinates_exact={str(v):[x.sexpr() for x in row] for v,row in concrete.items()},
                              coordinates_approx={str(v):list(map(approximate,row)) for v,row in concrete.items()})
                atomic_json(out/'geometry.json',proof)
                break
            if failure in active:
                raise ArithmeticError('Local metric point disagrees with asserted geometry')
            active.add(failure)
            solver.add(*problem.geometry[failure][1])
    result['seconds'] = monotonic()-began
    atomic_json(out/'result.json',result)
    return result

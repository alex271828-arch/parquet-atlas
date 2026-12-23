"""Closed-box isolation around an already certified complete metric body.

This module proves at most one root of the *full Cartesian metric system* in
a rational box. Existence must already have been established independently by
the caller. An accepted box may safely replace exact point blocking.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import sys
from time import monotonic

import numpy as np
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
from exact import Problem, atomic_json, face_digest, payload_digest, z
from positive import certify_unique_box


def rational_ball(value):
    value = Fraction(value)
    return arb(value.numerator)/value.denominator


def dag_variables(expressions):
    """Visit shared polynomial DAG nodes once, including derived coordinates."""
    variables, seen, todo = {}, set(), list(expressions)
    while todo:
        expression = todo.pop()
        identity = expression.get_id()
        if identity in seen:
            continue
        seen.add(identity)
        if z.is_const(expression) and expression.decl().kind() == z.Z3_OP_UNINTERPRETED:
            if expression.sort().kind() != z.Z3_REAL_SORT:
                raise ValueError('Metric isolation supports real variables only')
            variables[identity] = expression
        else:
            todo.extend(expression.children())
    return list(variables.values())


class PolynomialJets:
    """Sparse first derivatives of supported rational-polynomial Z3 ASTs."""

    def __init__(self, variables, equations):
        self.variables = {v.get_id(): i for i, v in enumerate(variables)}
        self.instructions = []
        self.indices = {}
        self.outputs = []
        for equality in equations:
            if not z.is_eq(equality):
                raise ValueError('Only equality residuals can be differentiated')
            self.outputs.append((self.compile(equality.arg(0)), self.compile(equality.arg(1))))

    def compile(self, expression):
        key = expression.get_id()
        if key in self.indices:
            return self.indices[key]
        if key in self.variables:
            instruction = ('var', self.variables[key])
        elif z.is_rational_value(expression):
            instruction = ('const', Fraction(expression.numerator_as_long(), expression.denominator_as_long()))
        elif z.is_int_value(expression):
            instruction = ('const', Fraction(expression.as_long()))
        else:
            operation = expression.decl().kind()
            children = expression.children()
            if operation in (z.Z3_OP_ADD, z.Z3_OP_SUB, z.Z3_OP_MUL):
                name = {z.Z3_OP_ADD:'add', z.Z3_OP_SUB:'sub', z.Z3_OP_MUL:'mul'}[operation]
                instruction = (name, tuple(self.compile(c) for c in children))
            elif operation == z.Z3_OP_UMINUS:
                instruction = ('neg', self.compile(children[0]))
            elif operation == z.Z3_OP_DIV:
                denominator = z.simplify(children[1])
                if not z.is_rational_value(denominator) or denominator.as_fraction() == 0:
                    raise ValueError('Only division by nonzero rational constants is supported')
                instruction = ('scale', self.compile(children[0]), 1/Fraction(denominator.as_fraction()))
            elif operation == z.Z3_OP_POWER:
                exponent = z.simplify(children[1])
                if not z.is_rational_value(exponent):
                    raise ValueError('Unsupported nonrational exponent')
                power = Fraction(exponent.as_fraction())
                if power.denominator != 1 or power < 0:
                    raise ValueError('Only nonnegative integer powers are supported')
                instruction = ('power', self.compile(children[0]), int(power))
            elif operation == z.Z3_OP_TO_REAL:
                instruction = ('identity', self.compile(children[0]))
            else:
                raise ValueError(f'Unsupported polynomial AST operation: {expression.decl()}')
        index = len(self.instructions)
        self.instructions.append(instruction)
        self.indices[key] = index
        return index

    @staticmethod
    def add(a, b, sign=1):
        value, derivative = a[0]+sign*b[0], dict(a[1])
        for key, term in b[1].items():
            derivative[key] = derivative.get(key, arb(0))+sign*term
        return value, derivative

    @staticmethod
    def multiply(a, b):
        derivative = {key: term*b[0] for key, term in a[1].items()}
        for key, term in b[1].items():
            derivative[key] = derivative.get(key, arb(0))+a[0]*term
        return a[0]*b[0], derivative

    def evaluate(self, box):
        values = []
        for instruction in self.instructions:
            operation = instruction[0]
            if operation == 'const':
                result = rational_ball(instruction[1]), {}
            elif operation == 'var':
                result = box[instruction[1]], {instruction[1]:arb(1)}
            elif operation == 'identity':
                result = values[instruction[1]]
            elif operation in ('neg', 'scale'):
                original = values[instruction[1]]
                factor = arb(-1) if operation == 'neg' else rational_ball(instruction[2])
                result = original[0]*factor, {key:term*factor for key,term in original[1].items()}
            elif operation == 'power':
                original, power = values[instruction[1]], instruction[2]
                if power == 0:
                    result = arb(1), {}
                else:
                    factor = power*original[0]**(power-1)
                    result = original[0]**power, {key:term*factor for key,term in original[1].items()}
            else:
                terms = [values[index] for index in instruction[1]]
                if operation == 'mul':
                    result = arb(1), {}
                    for term in terms:
                        result = self.multiply(result, term)
                elif operation == 'add':
                    result = arb(0), {}
                    for term in terms:
                        result = self.add(result, term)
                elif operation == 'sub':
                    result = terms[0]
                    for term in terms[1:]:
                        result = self.add(result, term, -1)
                else:
                    raise AssertionError(operation)
            values.append(result)
        residuals, jacobian = [], []
        for left, right in self.outputs:
            value, derivative = self.add(values[left], values[right], -1)
            residuals.append(value)
            jacobian.append([derivative.get(j, arb(0)) for j in range(len(box))])
        return residuals, jacobian


def metric_variable_enclosures(problem, gram_result):
    """Map every exact-model variable to its known physical/root enclosure."""
    labels = sorted(problem.points)
    coordinates = gram_result['coordinate_balls']
    if set(coordinates) != {str(v) for v in labels}:
        raise ValueError('Accepted body has different vertex labels')
    anchor = max(problem.faces, key=len)[:3]
    if gram_result.get('canonical_anchor') != anchor:
        raise ValueError('Accepted body uses a different coordinate gauge')
    variables = sorted(dag_variables(problem.metric), key=lambda v: str(v.decl().name()))
    covered = {v.get_id() for v in variables}
    coordinate_variables = dag_variables(expression for row in problem.points.values() for expression in row)
    if any(v.get_id() not in covered for v in coordinate_variables):
        raise ValueError('A geometric coordinate variable is absent from the metric equations')
    enclosures = []
    for variable in variables:
        name = str(variable.decl().name())
        coordinate = re.fullmatch(r'p([0-9]+)_([0-2])', name)
        turn = re.fullmatch(r'turn_([0-9]+)', name)
        if coordinate:
            vertex, axis = map(int, coordinate.groups())
            if vertex >= len(labels):
                raise ValueError('Metric variable index is outside the vertex list')
            enclosure = arb(coordinates[str(labels[vertex])][axis])
        elif name == 'anchor_height':
            enclosure = arb(coordinates[str(anchor[2])][1])
        elif turn:
            enclosure = 2*(2*arb.pi()/int(turn.group(1))).cos()
        else:
            raise ValueError(f'No certified enclosure for metric variable {name}')
        if not enclosure.is_finite():
            raise ValueError(f'Nonfinite accepted-root enclosure for {name}')
        enclosures.append(enclosure)
    return variables, enclosures


def _isolate_metric_box(faces, certified_pose, powers=range(4,21), precision=256):
    """Prove a closed rational box contains exactly one already-known metric root.

    This internal experiment trusts an already established positive certificate;
    the booleans in arbitrary imported JSON are not an independent proof. Output
    binds the upstream certificate and records that trust boundary explicitly.
    """
    began = monotonic()
    if not (certified_pose.get('metric_existence_proved') is True and
            certified_pose.get('positive_certified') is True and
            certified_pose.get('geometry', {}).get('geometry_certified') is True):
        raise ValueError('A previously certified complete metric body is required')
    if certified_pose.get('faces_sha256', face_digest(faces)) != face_digest(faces):
        raise ValueError('The accepted certificate belongs to a different face pattern')
    representation = ({'coordinate_model':certified_pose['coordinate_model']}
                      if 'coordinate_model' in certified_pose else
                      {'coordinates_exact':certified_pose['coordinates_exact']}
                      if 'coordinates_exact' in certified_pose else
                      {'coordinate_balls':certified_pose['coordinate_balls']})
    result = dict(schema='srp-v8-metric-isolation-1', isolated=False,
                  unique_root_proved=False, root_contained=False,
                  existence_source='previously_certified_metric_body',
                  existence_reproved=False, trusted_upstream_required=True,
                  global_search_complete=False, faces_sha256=face_digest(faces),
                  accepted_certificate_sha256=payload_digest(certified_pose),
                  pose_sha256=payload_digest(representation),
                  accepted_coordinate_model_sha256=payload_digest(certified_pose.get('coordinate_model',
                                                                    certified_pose['coordinate_balls'])),
                  automatic_certificate_replay=False, precision_bits=precision,
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), attempts=[])
    with ctx.workprec(precision):
        problem = Problem(faces)
        result['setup_stages_seconds'] = dict(problem=monotonic()-began)
        stage = monotonic()
        variables, root = metric_variable_enclosures(problem, certified_pose)
        result['setup_stages_seconds']['variables_and_enclosures'] = monotonic()-stage
        stage = monotonic()
        equations = [row for row in problem.metric if z.is_eq(row)]
        formula = [row.sexpr() for row in problem.metric]
        names = [str(v.decl().name()) for v in variables]
        result.update(variable_count=len(variables), equation_count=len(equations),
                      variable_order=names, variables=names,
                      metric_sha256=payload_digest(dict(variables=names, formula=formula)))
        jets = PolynomialJets(variables, equations)
        result['setup_stages_seconds']['formula_hash_and_polynomial_dag'] = monotonic()-stage
        result['polynomial_dag_nodes'] = len(jets.instructions)
        centers = [Fraction(float(value.mid())) for value in root]
        result['setup_seconds'] = monotonic()-began
        _, point_jacobian = jets.evaluate([rational_ball(value) for value in centers])
        midpoint = np.array([[float(x.mid()) for x in row] for row in point_jacobian])
        result['numerical_jacobian_rank'] = int(np.linalg.matrix_rank(midpoint))
        result['smallest_singular_value'] = float(np.linalg.svd(midpoint, compute_uv=False)[-1])
        for power in powers:
            trial = monotonic()
            radius = Fraction(1,2**int(power))
            intervals = [(center-radius,center+radius) for center in centers]
            contained = all(rational_ball(lo) < value.lower() and value.upper() < rational_ball(hi)
                            for (lo,hi),value in zip(intervals,root))
            if not contained:
                result['attempts'].append(dict(radius_power=int(power), accepted_root_strictly_inside=False))
                continue
            box = [rational_ball(center)+arb(0,rational_ball(radius)) for center in centers]
            residuals, jacobian = jets.evaluate(box)
            if any(not value.contains(0) for value in residuals):
                raise ArithmeticError('Accepted metric root is inconsistent with box residual enclosure')
            proof = certify_unique_box(jacobian)
            result['attempts'].append(dict(radius_power=int(power), accepted_root_strictly_inside=True,
                                           unique_root_proved=proof['unique_root_proved'],
                                           norm_upper=proof.get('norm_upper'), seconds=monotonic()-trial))
            if proof['unique_root_proved']:
                result.update(isolated=True, radius_power=int(power), accepted_root_strictly_inside=True,
                              unique_root_proved=True, root_contained=True,
                              bounds={name:[str(lo),str(hi)] for name,(lo,hi) in zip(names,intervals)},
                              box=[dict(variable=name,lo=str(lo),hi=str(hi))
                                   for name,(lo,hi) in zip(names,intervals)], uniqueness=proof,
                              closed_box=True, complement='OR(variable < lo, variable > hi)',
                              conclusion='Exactly one full metric root in this closed box, using trusted prior existence')
                break
        result['seconds'] = monotonic()-began
    return result


def isolate_metric_box(faces, certified_pose, powers=range(4,21), precision=256):
    """Fail closed when a chart, derivative, or rank check is unsupported."""
    began = monotonic()
    try:
        return _isolate_metric_box(faces,certified_pose,powers,precision)
    except (ValueError,ArithmeticError,OverflowError) as error:
        return dict(schema='srp-v8-metric-isolation-1', isolated=False,
                    unique_root_proved=False,root_contained=False,
                    global_search_complete=False,reason=str(error),
                    existence_reproved=False,seconds=monotonic()-began)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('accepted_pose',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--precision',type=int,default=256)
    args = parser.parse_args()
    result = isolate_metric_box(json.loads(args.input.read_text())['faces'],
                                json.loads(args.accepted_pose.read_text()),precision=args.precision)
    atomic_json(args.output,result)
    print(json.dumps({k:result.get(k) for k in ('isolated','variable_count','equation_count',
                     'numerical_jacobian_rank','smallest_singular_value','setup_seconds','seconds','reason')}))
    return 0 if result['isolated'] else 3


if __name__ == '__main__':
    raise SystemExit(main())

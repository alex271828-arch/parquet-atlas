"""Exact affine-coordinate and quadratic row elimination for regular panels.

Each round derives every affine consequence in the linear span of the current
quadrics, solves it exactly, and substitutes into the remaining equations.
A model lifts back to all vertices by stored affine maps. No square roots or
sign charts occur in this reduction. A positive square root converts the
oblique coordinates to the canonical Cartesian anchor used by v8.
"""
from fractions import Fraction
from functools import cached_property, lru_cache
from itertools import combinations
from pathlib import Path
import sys
from time import monotonic

import sympy as sp

HERE = Path(__file__).resolve().parent
V8 = HERE.parent / 'regular-face-enumerator-v8'
MODEL = HERE.parent / 'srp-realizations-v0.1'
if str(V8) not in sys.path:
    sys.path.append(str(V8))
from runtime import load_z3

z = load_z3()
from universal_exact.model import orient, Problem as CartesianProblem
if str(MODEL) not in sys.path:
    sys.path.append(str(MODEL))
from exact_model import get_field

CONST = -1


def _add(target, key, change):
    value = target.get(key, 0) + change
    if value:
        target[key] = value
    else:
        target.pop(key, None)


def _axpy(target, scale, source, field):
    if scale:
        for key, coefficient in source.items():
            _add(target, key, field.mul(scale, coefficient))


def _echelon(rows, field):
    pivots = {}
    independent = []
    for index, original in enumerate(rows):
        row = {k:v for k,v in original.items() if v}
        while row:
            lead = min(row)
            if lead not in pivots:
                factor = field.inv(row[lead])
                pivots[lead] = {k:field.mul(v, factor) for k,v in row.items()}
                independent.append(index)
                break
            _axpy(row, -row[lead], pivots[lead], field)
    return pivots, independent


def _initial_coordinates(faces, labels, field):
    index = {v:i for i,v in enumerate(labels)}
    count = len(labels)
    anchor = max(faces, key=len)
    rows = []
    for face in faces:
        turn = field.one+field.u[len(face)]
        for i in range(len(face)-3):
            rows.append(dict(zip((index[v] for v in face[i:i+4]),
                                 (-field.one,turn,-turn,field.one))))
    for v, position in zip(anchor[:3], ((0,0,0),(1,0,0),(1,1,0))):
        row = {index[v]:field.one}
        row.update({count+j:-field.one for j,x in enumerate(position) if x})
        rows.append(row)
    pivots, _ = _echelon(rows, field)
    if any(k>=count for k in pivots):
        return None, 0
    free = [i for i in range(count) if i not in pivots]
    coordinates = [[{} for _ in range(3)] for _ in labels]
    for k,i in enumerate(free):
        coordinates[i] = [{3*k+j:field.one} for j in range(3)]
    for i,row in sorted(pivots.items(), reverse=True):
        for j in range(3):
            form = coordinates[i][j]
            if count+j in row:
                form[CONST] = -row[count+j]
            for v, coefficient in row.items():
                if i<v<count:
                    _axpy(form, -coefficient, coordinates[v][j], field)
    return coordinates, 3*len(free)


def _chords(faces, labels, field):
    index = {v:i for i,v in enumerate(labels)}
    chords = {}
    for face in faces:
        for i,j in combinations(range(3), 2):
            pair = tuple(sorted((index[face[i]],index[face[j]])))
            target = field.chord(len(face),j-i)
            if pair in chords and chords[pair] != target:
                return None
            chords[pair] = target
    return sorted(chords.items())


def _chord_form(coordinates, pair, field):
    i,j = pair
    delta = []
    for a,b in zip(coordinates[i],coordinates[j]):
        form = dict(a)
        _axpy(form,-field.one,b,field)
        delta.append(form)
    return delta


def _quadratic_row(delta, target, turn, dimension, field):
    count_quadratic = dimension*(dimension+1)//2
    constant_col = count_quadratic+dimension
    row = {constant_col:-target}
    for a,b,scale in ((0,0,field.one),(1,1,field.one),(2,2,field.one),(0,1,turn)):
        for i,ci in delta[a].items():
            for j,cj in delta[b].items():
                k,l = sorted((i,j))
                if l == CONST:
                    col = constant_col
                elif k == CONST:
                    col = count_quadratic+l
                else:
                    col = k*dimension-k*(k-1)//2+l-k
                _add(row,col,field.mul(scale,field.mul(ci,cj)))
    return row


def _substitute(coordinates, dimension, linear, field):
    free = sorted(set(range(dimension))-set(linear))
    replacement = [{} for _ in range(dimension)]
    for i,old in enumerate(free):
        replacement[old] = {i:field.one}
    for pivot,row in sorted(linear.items(),reverse=True):
        form = replacement[pivot]
        if dimension in row:
            form[CONST] = -row[dimension]
        for j, coefficient in row.items():
            if pivot<j<dimension:
                _axpy(form,-coefficient,replacement[j],field)
    def rewrite(form):
        new = {CONST:form[CONST]} if CONST in form else {}
        for j,v in form.items():
            if j != CONST:
                _axpy(new,v,replacement[j],field)
        return new
    return [[rewrite(form) for form in row] for row in coordinates], len(free)


def build_reduction(faces):
    began = monotonic()
    faces = orient(faces)
    labels = sorted({v for face in faces for v in face})
    field = get_field(tuple(sorted({len(f) for f in faces})))
    coordinates, dimension = _initial_coordinates(faces,labels,field)
    chords = _chords(faces,labels,field)
    model = dict(schema='srp-affine-reduction-1',labels=labels,faces=faces,
                 field=field.descriptor(),turns={str(n):field.serial(x) for n,x in field.u.items()},
                 affine_variables=dimension, rounds=[], inconsistent=False)
    def contradiction(reason):
        return dict(model, inconsistent=True, reason=reason, seconds=monotonic()-began)
    if coordinates is None:
        return contradiction('affine panel identities contradict the fixed anchor')
    if chords is None:
        return contradiction('one labeled pair has incompatible prescribed chord lengths')
    turn = field.u[len(max(faces,key=len))]
    while True:
        deltas = [_chord_form(coordinates,pair,field) for pair,target in chords]
        rows = [_quadratic_row(delta,target,turn,dimension,field)
                for delta,(_,target) in zip(deltas,chords)]
        pivots, independent = _echelon(rows,field)
        quadratic_count = dimension*(dimension+1)//2
        if quadratic_count+dimension in pivots:
            return contradiction('row span of substituted face quadrics contains a nonzero constant')
        linear = {p-quadratic_count:{j-quadratic_count:v for j,v in row.items()}
                  for p,row in pivots.items() if p>=quadratic_count}
        model['rounds'].append(dict(variables=dimension,chords=len(rows),rank=len(pivots),
                                    independent_affine_consequences=len(linear)))
        if not linear:
            break
        coordinates, dimension = _substitute(coordinates,dimension,linear,field)
    def encode(form):
        return {str(k):field.serial(v) for k,v in sorted(form.items())}
    model.update(variables=dimension,
                 coordinates=[[encode(form) for form in row] for row in coordinates],
                 chords=[dict(pair=list(chords[i][0]),target=field.serial(chords[i][1]),
                              delta=[encode(form) for form in deltas[i]]) for i in independent],
                 seconds=monotonic()-began)
    return model


@lru_cache(None)
def _turn_isolator(size):
    x = sp.Symbol('x')
    polynomial = sp.Poly(sp.minpoly(2*sp.cos(2*sp.pi/size),x),x)
    return tuple(str(t) for t in polynomial.intervals(eps=sp.Rational(1,1000))[-1][0])


class ReducedProblem:
    """A v8-compatible exact metric problem with lazy symbolic geometry groups."""

    def __init__(self, cycles, positive_defect=False):
        data = self.reduction = build_reduction(cycles)
        self.faces = data['faces']
        self.labels = data['labels']
        self.anchor = max(self.faces,key=len)
        self.defects = {v:2-sum((Fraction(len(f)-2,len(f)) for f in self.faces if v in f),Fraction())
                        for v in self.labels}
        self.positive_defect = positive_defect
        self.bad_defect = next((v for v in self.labels if positive_defect and self.defects[v]<=0),None)
        self.metric = []
        self.field = z.Real('v9_face_field') if data['field']['polynomial'] is not None else None
        self.variables = [z.Real(f'v9_coord_{i}') for i in range(data.get('variables',0))]
        self._coefficients = {}
        self.turns = {int(n):self.coefficient(value) for n,value in data['turns'].items()}
        if self.field is not None:
            self.metric.append(self.coefficient(data['field']['polynomial'])==0)
            for n,turn in self.turns.items():
                lo,hi = _turn_isolator(n)
                self.metric.extend([turn>=z.RealVal(lo),turn<=z.RealVal(hi)])
        self.height = z.Real('v9_anchor_height')
        q = self.turns[len(self.anchor)]/2
        self.metric.extend([self.height>0,self.height*self.height==1-q*q])
        if self.bad_defect is not None or data['inconsistent']:
            self.metric.append(z.BoolVal(False))
        self.oblique = {v:[self.form(f) for f in row] for v,row in zip(self.labels,data.get('coordinates',[]))}
        self.points = {v:[z.simplify(x+q*y),z.simplify(self.height*y),zz] for v,(x,y,zz) in self.oblique.items()}
        for chord in data.get('chords',[]):
            x,y,zz = map(self.form,chord['delta'])
            self.metric.append(x*x+y*y+zz*zz+2*q*x*y==self.coefficient(chord['target']))

    def coefficient(self, coefficients):
        key = tuple(coefficients)
        if key not in self._coefficients:
            if not coefficients:
                value = z.RealVal(0)
            elif self.field is None:
                if len(coefficients)>1:
                    raise ValueError('Nonrational coefficient in a rational face model')
                value = z.RealVal(coefficients[0])
            else:
                value = z.RealVal(coefficients[-1])
                for c in reversed(coefficients[:-1]):
                    value = value*self.field+z.RealVal(c)
            self._coefficients[key] = value
        return self._coefficients[key]

    def form(self, form):
        terms = [self.coefficient(c) if int(i)==CONST else self.coefficient(c)*self.variables[int(i)]
                 for i,c in form.items()]
        return z.simplify(z.Sum(terms)) if terms else z.RealVal(0)

    @cached_property
    def geometry(self):
        from radial import symbolic_groups
        if self.reduction['inconsistent']:
            return []
        return symbolic_groups(self.oblique,self.faces)

    def source_substitution(self):
        """v8 metric variables in the canonical Cartesian chart, including constants."""
        mapping = {'anchor_height':self.height}
        mapping.update({f'turn_{n}':c for n,c in self.turns.items()})
        for i,v in enumerate(self.labels):
            for j,coordinate in enumerate(self.points[v]):
                mapping[f'p{i}_{j}'] = coordinate
        return mapping

    @cached_property
    def original_problem(self):
        return CartesianProblem(self.faces,self.positive_defect)

    @cached_property
    def substitutions(self):
        from exact import metric_variables
        if self.reduction['inconsistent']:
            return []
        mapping = self.source_substitution()
        return [(variable,mapping[str(variable.decl().name())])
                for variable in metric_variables(self.original_problem)]

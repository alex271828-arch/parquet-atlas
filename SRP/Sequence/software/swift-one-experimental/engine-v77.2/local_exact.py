"""Selected exact scalar and local-prefix arithmetic; no search loop.

The reviewed translators and Program are preserved independently of any solver
scheduler. Unsupported constants remain explicit errors, never exclusions.
"""
import ast
import ctypes
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import sys
from time import monotonic
from types import SimpleNamespace
import sympy as S

HERE=Path(__file__).resolve().parent
VENDOR=Path(os.environ.get('PDE_ENGINE_VENDOR',str(
    HERE.parent/'vendor'))).resolve()
PRESERVED={
    'exact':'backend/software/regular-face-enumerator-v8/exact.py',
    'roots':'backend/software/regular-face-panel-folder-v13/roots.py',
    'fold_exact':'backend/fold_exact.py','listed_metrics':'backend/listed_metrics.py',
    'algebraic':'backend/software/srp-realizations-v0.1/algebraic.py',
    'trivalent_metric':'backend/trivalent_metric.py'}
PRESERVED_PACKAGES={
    'one_parameter':'one_parameter',
    'universal_exact':'backend/software/regular-face-enumerator-v8/universal_exact',
    'star_geometry':'backend/software/regular-face-star-realizer-v16.3.3/star_geometry'}


def preserved_origins():
    """Pin actual selected modules, not any directory under a vendor ancestor."""
    for name,module in list(sys.modules.items()):
        relative=PRESERVED.get(name)
        if relative is None:
            for prefix,folder in PRESERVED_PACKAGES.items():
                if name==prefix or name.startswith(prefix+'.'):
                    suffix=name[len(prefix):].lstrip('.').replace('.','/')
                    candidate=VENDOR/folder/suffix
                    expected=candidate.with_suffix('.py')if suffix else candidate/'__init__.py'
                    if not expected.is_file():expected=candidate/'__init__.py'
                    relative=str(expected.relative_to(VENDOR));break
        if relative is not None:
            expected=(VENDOR/relative).resolve()
            if module is None or not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=expected:
                raise ImportError('A foreign preserved exact helper is already loaded: '+name)
            current=sys.modules.get('runtime')
            if current is not None and hasattr(current,'source_manifest'):
                if relative not in current.source_manifest():raise ImportError('Unbound preserved exact helper: '+name)

def selected_runtime():
    for name in ('runtime','sympy_runtime','checkpoint_store'):
        module=sys.modules.get(name)
        if module is not None and (not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=HERE/(name+'.py')):
            raise ImportError('A foreign '+name+' is already loaded')
    preserved_origins()
    sys.path[:]=[str(HERE)]+[p for p in sys.path if p!=str(HERE)]

selected_runtime()
import runtime
if runtime.VENDOR!=VENDOR:raise ImportError('Selected preserved runtime root changed')
selected_runtime()
import checkpoint_store as C
z=runtime.load_z3()
selected_runtime()
# Bind the original lazy scalar dependencies while their transitive names are
# checked. Neither import executes a search or reconstructs a scalar.
import fold_exact
import listed_metrics
selected_runtime()
if fold_exact.z is not z:raise ImportError('Preserved scalar parser captured another Z3 runtime')

def exact_z3_scalar(text):
    # Existing data-only SMT numeral/root parser; never Python eval.
    from fold_exact import algebraic_value
    return algebraic_value(text)


def qqbar(value):
    """Convert an exact Z3 numeral using its minimal polynomial and real rank."""
    value=z.simplify(value)
    if z.is_rational_value(value):return runtime.A(value.as_fraction())
    if not z.is_algebraic_value(value):raise ArithmeticError('Model scalar is not a real algebraic numeral')
    from listed_metrics import primitive,real_root_count
    coefficients=primitive([Fraction(c.as_fraction()) for c in value.poly()])
    rank=value.index();count=real_root_count(coefficients)
    if not 1<=rank<=count:raise ArithmeticError('Invalid real algebraic root rank')
    # This convention conversion is the inverse of the preserved listed_metrics
    # adapter: Z3 is increasing among real roots, FLINT is decreasing real first.
    result=runtime.parse('PolynomialRootIndexed(List('+', '.join(map(str,coefficients))+'), '+str(count-rank+1)+')')
    from listed_metrics import scalar
    if scalar(result.text())!=(coefficients,rank):raise ArithmeticError('Root convention conversion failed')
    return result


class Translator:
    """Exact SymPy polynomial AST translation, including real algebraic constants."""
    def __init__(self,symbols):
        if len(set(map(str,symbols)))!=len(symbols):raise ValueError('Duplicate symbol names')
        self.symbols={s:z.Real(str(s)) for s in symbols};self.constants={};self.constraints=[];self.cache={}

    def __call__(self,expr):
        expr=S.sympify(expr)
        if expr in self.cache:return self.cache[expr]
        if expr.has(S.Float):raise ValueError('Floating coefficients are not exact')
        if expr in self.symbols:answer=self.symbols[expr]
        elif expr.is_Rational:answer=z.RealVal(str(expr.p))/z.RealVal(str(expr.q))
        elif isinstance(expr,S.CRootOf):
            if expr.is_real is not True:raise ValueError('Nonreal algebraic coefficient')
            interval=expr._get_interval();a,b=interval.a,interval.b
            lo=z.RealVal(str(a));hi=z.RealVal(str(b));variable=z.Real('algebraic_coefficient_'+str(len(self.constants)))
            if str(variable) in {str(s) for s in self.symbols}:raise ValueError('Coefficient symbol collision')
            coefficients=expr.poly.all_coeffs();polynomial=z.RealVal(0)
            for c in coefficients:polynomial=polynomial*variable+self(c)
            self.constraints.extend([polynomial==0,variable>lo,variable<hi]);self.constants[expr]=variable;answer=variable
        elif expr.is_Add:answer=sum((self(term) for term in expr.args),z.RealVal(0))
        elif expr.is_Mul:
            answer=z.RealVal(1)
            for term in expr.args:answer=answer*self(term)
        elif expr.is_Pow:
            base,power=expr.args
            if power.is_Integer and power>=0:answer=self(base)**int(power)
            elif not expr.free_symbols and power.is_Rational:
                if expr.is_real is False:raise ValueError('Nonreal algebraic coefficient')
                numerator,denominator=int(power.p),int(power.q)
                base_value=self(base)
                if denominator==1:root=base_value
                elif denominator==2 and (z.is_rational_value(z.simplify(base_value)) or z.is_algebraic_value(z.simplify(base_value))):
                    root=z.simplify(z.Sqrt(base_value))
                else:
                    root_key=S.Pow(base,S.Rational(1,denominator))
                    if root_key in self.constants:root=self.constants[root_key]
                    else:
                        root=z.Real('algebraic_coefficient_'+str(len(self.constants)))
                        if str(root) in {str(s) for s in self.symbols}:raise ValueError('Coefficient symbol collision')
                        self.constants[root_key]=root
                        self.constraints.append(root**denominator==base_value)
                        if denominator%2==0:self.constraints.append(root>=0)
                answer=root**abs(numerator)
                if numerator<0:
                    self.constraints.append(answer!=0);answer=z.RealVal(1)/answer
            else:raise ValueError('Nonpolynomial or unsupported algebraic power')
        elif expr.free_symbols:raise ValueError('Undefined DAG symbol: '+str(expr))
        else:
            simplified=S.simplify(expr)
            if simplified==expr:raise ValueError('Unsupported exact coefficient: '+str(expr))
            answer=self(simplified)
        self.cache[expr]=answer
        return answer

exact=SimpleNamespace(runtime=runtime,z=z,Translator=Translator,
                      exact_z3_scalar=exact_z3_scalar,qqbar=qqbar)


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def rational(value):
    if type(value) not in (str, int):
        raise ValueError('Exact integer or rational string required')
    return Fraction(value)


def expression(text, names=None):
    """Data-only arithmetic grammar for producer coefficient metadata."""
    names = {} if names is None else names
    def visit(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return S.Integer(node.value)
        if isinstance(node, ast.Name) and node.id in names:
            return names[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            a = visit(node.operand)
            return a if isinstance(node.op, ast.UAdd) else -a
        if isinstance(node, ast.BinOp):
            a, b = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add): return a + b
            if isinstance(node.op, ast.Sub): return a - b
            if isinstance(node.op, ast.Mult): return a * b
            if isinstance(node.op, ast.Div): return a / b
            if isinstance(node.op, ast.Pow): return a ** b
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'sqrt' and len(node.args) == 1 and not node.keywords):
            return S.sqrt(visit(node.args[0]))
        raise ValueError('Unsupported exact coefficient expression')
    if not isinstance(text, str): raise ValueError('Expression must be a string')
    answer = visit(ast.parse(text, mode='eval').body)
    if answer.has(S.Float, S.nan, S.zoo, S.oo, -S.oo):
        raise ValueError('Nonfinite or inexact coefficient')
    return answer


def constant(text):
    tr = exact.Translator([])
    value = z.simplify(tr(expression(text)))
    if not all(z.is_true(z.simplify(c)) for c in tr.constraints):
        raise ValueError('Unsupported or unproved constant guard')
    if not (z.is_rational_value(value) or z.is_algebraic_value(value)):
        raise ValueError('Coefficient is not an exact real numeral')
    return value


def polynomial(terms, variables):
    value = z.RealVal(0)
    if not isinstance(terms, list): raise ValueError('Sparse polynomial must be a list')
    seen = set()
    for item in terms:
        if not isinstance(item, list) or len(item) != 2:
            raise ValueError('Malformed polynomial term')
        monomial, coefficient = item
        if (not isinstance(monomial, list) or len(monomial) != len(variables)
                or any(type(e) is not int or e < 0 for e in monomial)):
            raise ValueError('Invalid monomial')
        if tuple(monomial) in seen: raise ValueError('Duplicate monomial')
        seen.add(tuple(monomial))
        q = rational(coefficient)
        term = z.RealVal(str(q.numerator)) / z.RealVal(str(q.denominator))
        for variable, power in zip(variables, monomial):
            if power: term *= variable ** power
        value += term
    return value


def _names(names):
    if (not isinstance(names, list) or any(not isinstance(n, str) or not n for n in names)
            or len(names) != len(set(names))):
        raise ValueError('Distinct variable names required')
    return [z.Real(n) for n in names]


class Program:
    def __init__(self, document):
        self.names = document['variables']; self.variables = _names(self.names)
        self.constraints = [polynomial(p, self.variables) == 0 for p in document['equations']]
        for guard in document.get('guards', []):
            if guard['relation'] != '>0': raise ValueError('Only strict positive guards supported')
            self.constraints.append(polynomial(guard['expression'], self.variables) > 0)
        self.coordinates = []
        self.labels = []
        for label, point in document['points']:
            if type(label) is not int or label in self.labels or len(point) != 3:
                raise ValueError('Distinct integer labels and three coordinates required')
            self.labels.append(label)
            self.coordinates.append(tuple(polynomial(p, self.variables) for p in point))
        if not self.labels: raise ValueError('A nonempty known-coordinate image is required')
        self.flat = [c for point in self.coordinates for c in point]
        # A fixed positive diagonal change of coordinates preserves injectivity.
        # Thus this rational guard is equivalent to Euclidean squared distance>0.
        self.distinct_pairs = list(combinations(range(len(self.labels)), 2))
        for i, j in self.distinct_pairs:
            self.constraints.append(sum((a-b)**2 for a,b in zip(self.coordinates[i], self.coordinates[j])) > 0)
        scales = document.get('euclidean_scale', ['1', '1', '1'])
        if not isinstance(scales, list) or len(scales) != 3: raise ValueError('Three positive scales required')
        self.scales = [constant(text) for text in scales]
        if not all(z.is_true(z.simplify(c > 0)) for c in self.scales):
            raise ValueError('Euclidean scales must be strictly positive')
        embedding = document.get('embedding')
        if embedding is not None:
            name = embedding['variable']
            if name not in self.names: raise ValueError('Missing coefficient variable')
            theta = S.Symbol(name)
            minimum = S.Poly(expression(embedding['minimal_polynomial'], {name: theta}), theta, domain=S.QQ)
            lo, hi = map(rational, embedding['interval'])
            if lo >= hi or minimum.degree() != embedding['degree']:
                raise ValueError('Invalid coefficient interval or degree')
            if minimum.count_roots(S.Rational(lo), S.Rational(hi)) != 1 or minimum.eval(lo) == 0 or minimum.eval(hi) == 0:
                raise ValueError('Coefficient interval does not uniquely isolate a root')
            selected = constant(embedding['selected_expression'])
            scalar = self.variables[self.names.index(name)]
            def evaluate(x):
                value = z.RealVal(0)
                for c in minimum.all_coeffs(): value = value*x + z.RealVal(str(c))
                return value
            if not all(z.is_true(z.simplify(c)) for c in
                       [evaluate(selected) == 0, selected > z.RealVal(str(lo)), selected < z.RealVal(str(hi))]):
                raise ValueError('Selected coefficient disagrees with its isolated embedding')
            self.constraints += [evaluate(scalar) == 0, scalar > z.RealVal(str(lo)), scalar < z.RealVal(str(hi))]
        # Reduced producers may retain every original row and coordinate map.
        # These rows are checked on each exact model, without a second solve.
        self.validation = []
        original = document.get('original_validation')
        if original is not None:
            old = _names(original['variables'])
            images = [polynomial(p, self.variables) for p in original['scalar_map']]
            if len(images) != len(old): raise ValueError('Incomplete original scalar map')
            substitutions = list(zip(old, images))
            self.validation += [z.substitute(polynomial(p, old), *substitutions) == 0
                                for p in original['equations']]
            for guard in original.get('guards', []):
                if guard['relation'] != '>0': raise ValueError('Unsupported original strict guard')
                self.validation.append(z.substitute(polynomial(guard['expression'], old), *substitutions) > 0)
            for label, point in original['points']:
                if label not in self.labels: raise ValueError('Lost original point')
                target = self.coordinates[self.labels.index(label)]
                if len(point) != 3: raise ValueError('Malformed original point')
                self.validation += [z.substitute(polynomial(p, old), *substitutions) == c
                                    for p, c in zip(point, target)]
            if sorted(label for label, _ in original['points']) != sorted(self.labels):
                raise ValueError('Original point labels disagree')

    def values(self, strings):
        if len(strings) != len(self.variables): raise ValueError('Incomplete model assignment')
        return [exact.exact_z3_scalar(s) for s in strings]

    def reconstruct(self, pending, deadline):
        values = self.values(pending['variable_values'])
        substitutions = list(zip(self.variables, values))
        for test in self.constraints + self.validation:
            if monotonic() >= deadline: raise TimeoutError('Exact model validation allowance')
            if not z.is_true(z.simplify(z.substitute(test, *substitutions))):
                raise ArithmeticError('Selected model failed an original exact constraint')
        coordinates = [z.simplify(z.substitute(c, *substitutions)) for c in self.flat]
        if any(not (z.is_rational_value(c) or z.is_algebraic_value(c)) for c in coordinates):
            raise ArithmeticError('Coordinate did not reconstruct exactly')
        points = {}
        for index, label in enumerate(self.labels):
            if monotonic() >= deadline: raise TimeoutError('Exact coordinate reconstruction allowance')
            points[label] = tuple(exact.qqbar(z.simplify(coordinates[3*index+j]*self.scales[j])) for j in range(3))
        return dict(variable_values=pending['variable_values'], coordinate_values=[c.sexpr() for c in coordinates],
                    points=runtime.pack(points), status='exact_local_prefix',
                    checked_original_constraints=len(self.constraints)+len(self.validation),
                    geometry_complete=False, realization_counts=None)

    def blocker(self, record):
        values = record['coordinate_values']
        if len(values) != len(self.flat): raise ValueError('Blocker must contain every local coordinate')
        return z.Or(*[c != exact.exact_z3_scalar(v) for c,v in zip(self.flat, values)])


class DlInfo(ctypes.Structure):
    _fields_ = [('dli_fname', ctypes.c_char_p), ('dli_fbase', ctypes.c_void_p),
                ('dli_sname', ctypes.c_char_p), ('dli_saddr', ctypes.c_void_p)]


def loaded_library(module):
    # z3core deletes its CDLL global after installing functions. The retained
    # Elementaries default owns the actual ctypes callable used by this API.
    bridge = module.z3core.Z3_get_version
    try:
        function = bridge.__defaults__[-1].f
        address = ctypes.cast(function, ctypes.c_void_p)
    except (AttributeError, IndexError, TypeError) as error:
        raise RuntimeError('Unsupported loaded Z3 Python/native bridge') from error
    process = ctypes.CDLL(None)
    try:
        dladdr = process.dladdr
    except AttributeError as error:
        raise RuntimeError('Cannot resolve the actual loaded Z3 image on this platform') from error
    dladdr.argtypes = [ctypes.c_void_p, ctypes.POINTER(DlInfo)]
    dladdr.restype = ctypes.c_int
    info = DlInfo()
    if not dladdr(address, ctypes.byref(info)) or not info.dli_fname:
        raise RuntimeError('The loaded Z3 function has no resolvable native image')
    return Path(info.dli_fname.decode()).resolve(strict=True)


def z3_identity(module):
    library = loaded_library(module)
    root = Path(module.__file__).resolve(strict=True).parent
    files = {p.relative_to(root).as_posix():sha256(p.read_bytes()).hexdigest()
             for p in sorted(root.rglob('*.py')) if '__pycache__' not in p.relative_to(root).parts}
    loaded = {}
    prefix = module.__name__+'.'
    for name, value in list(sys.modules.items()):
        if name == module.__name__ or name.startswith(prefix):
            path = Path(value.__file__).resolve(strict=True)
            try:
                relative = path.relative_to(root).as_posix()
            except ValueError as error:
                raise RuntimeError('Loaded Z3 bindings escape their bound package') from error
            if relative not in files:
                raise RuntimeError('Loaded Z3 binding is not covered by Python source inventory')
            loaded[name] = relative
    if module.__name__ not in loaded or module.__name__+'.z3core' not in loaded:
        raise RuntimeError('Missing actual loaded Z3 package or native bridge module')
    raw = json.dumps(files, sort_keys=True, separators=(',', ':')).encode()
    # All installed sources are bound, including modules not imported yet.
    # Optional later imports from this same inventory must not change identity.
    entries = {name:loaded[name] for name in (module.__name__, module.__name__+'.z3core')}
    return dict(version=module.get_full_version(), native_path=str(library),
                native_sha256=sha256(library.read_bytes()).hexdigest(),
                python_root=str(root), python_source_count=len(files),
                python_source_sha256=sha256(raw).hexdigest(), python_sources=files, loaded_modules=entries)

def exact_scalar(expression_value):
    """Convert a trusted SymPy constant only after exact guard verification."""
    translator=Translator([])
    value=z.simplify(translator(expression_value))
    if not all(z.is_true(z.simplify(c))for c in translator.constraints):
        raise ValueError('Unsupported or unproved constant guard')
    if not(z.is_rational_value(value)or z.is_algebraic_value(value)):
        raise ValueError('Coefficient is not an exact real numeral')
    return qqbar(value)


def save(path,data):
    selected_runtime()
    C._atomic_write(path,(json.dumps(data,sort_keys=True,separators=(',',':'))+'\n').encode())


def symbolic_identity():
    selected_runtime()
    return runtime.identity()['sympy']


def identity(document=None):
    """Bind source/input separately from exact mathematical values."""
    selected_runtime()
    current=runtime.identity();selected_runtime()
    sources={str(Path(p).resolve()):sha256(Path(p).read_bytes()).hexdigest()
             for p in (__file__,runtime.__file__,C.__file__,str(HERE/'sympy_runtime.py'))}
    return dict(input_sha256=digest(document)if document is not None else None,
                sources=sources,runtime=current,z3=z3_identity(z),sympy=current['sympy'])

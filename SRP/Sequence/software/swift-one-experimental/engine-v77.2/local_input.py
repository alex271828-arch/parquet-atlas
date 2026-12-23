"""Data-only local input conversion under the selected package arithmetic.

The coordinator must bind the completed exact affine/native producer stages.
This module neither establishes ideal equality nor calls a solver. Original
validation rows, scalar maps, point maps and real embedding remain unchanged.
"""
import ast
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
from local_exact import digest, rational, S

def lift(terms, count, algebraic):
    result = {}
    for monomial, coefficients in terms:
        if (len(monomial) != count or any(type(e) is not int or e < 0 for e in monomial)
                or not isinstance(coefficients, list)):
            raise ValueError('Malformed native field polynomial')
        if not algebraic and len(coefficients) > 1:
            raise ValueError('Nonrational coefficient in QQ system')
        for i, coefficient in enumerate(coefficients):
            q = rational(coefficient)
            key = tuple(monomial) + ((len(coefficients)-1-i,) if algebraic else ())
            result[key] = result.get(key, 0)+q
    return [[list(m), str(c)] for m,c in sorted(result.items()) if c]

def prepare(reconstruction, original, *, original_bytes_sha256):
    if original_bytes_sha256 != reconstruction['original_system_sha256']:
        raise ValueError('Original metric system hash changed')
    if original['field'] != reconstruction['field'] or original['variables'] != reconstruction['original_variables']:
        raise ValueError('Original coefficient basis or scalar order changed')
    field = reconstruction['field']; algebraic = field['degree'] > 1
    embedding = reconstruction['selected_real_embedding']
    if algebraic != (embedding is not None): raise ValueError('Missing selected real embedding')
    names = reconstruction['native_variables']
    oldnames = reconstruction['original_variables']
    theta = [] if embedding is None else [embedding['variable']]
    if set(theta) & (set(names) | set(oldnames)): raise ValueError('Coefficient variable collision')
    def new(p): return lift(p, len(names), algebraic)
    def old(p): return lift(p, len(oldnames), algebraic)
    scalar_map = [new(p) for p in reconstruction['original_scalar_map']]
    if len(scalar_map) != len(oldnames): raise ValueError('Incomplete original scalar reconstruction')
    if algebraic: scalar_map.append([[[0]*len(names)+[1], '1']])
    points = reconstruction['point_map']
    result = dict(variables=names+theta, equations=[new(p) for p in reconstruction['equations']], guards=[],
                  points=[[label,[new(p) for p in point]] for label,point in points],
                  embedding=embedding, euclidean_scale=reconstruction['euclidean_scale'],
                  original_validation=dict(variables=oldnames+theta,
                      equations=[old(row['terms']) for row in original['equations']], scalar_map=scalar_map,
                      guards=[dict(expression=old(g['expression']), relation=g['relation']) for g in original.get('guards', [])],
                      points=[[label,[old(p) for p in point]] for label,point in original['points']]),
                  producer=dict(kind='trusted_constant_affine_elimination',
                      reconstruction_sha256=digest(reconstruction), original_bytes_sha256=original_bytes_sha256,
                      original_payload_sha256=digest(original), elimination_steps=reconstruction['elimination_steps']),
                  geometry_complete=False, realization_counts=None)
    if 'refinement_lineage' in reconstruction:
        lineage=reconstruction['refinement_lineage']
        if not isinstance(lineage,dict)or lineage.get('schema')!='trusted-native-prefix-refinement-v2':
            raise ValueError('Checked native prefix refinement lineage required')
        # The coordinator validates the selected native producer and its
        # same-ideal/append joins. This converter only preserves that evidence.
        result['producer']['kind']='trusted_native_prefix_refinement_v2'
        result['producer']['refinement_lineage']=deepcopy(lineage)
    result['adapter_sha256'] = sha256(Path(__file__).read_bytes()).hexdigest()
    return result

def parse_basis(text, names, *, native_names=None):
    """Read comma-separated Singular polynomial data, never executable code."""
    if (not isinstance(text,str)or not text.strip()or not isinstance(names,list)
        or not names or len(set(names))!=len(names)
        or any(not isinstance(n,str)or re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',n)is None for n in names)):
        raise ValueError('Nonempty polynomial data and distinct identifier variables required')
    native_names=names if native_names is None else native_names
    if (not isinstance(native_names,list)or len(native_names)!=len(names)
        or len(set(native_names))!=len(native_names)
        or any(not isinstance(n,str)or re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',n)is None for n in native_names)):
        raise ValueError('A bijective native identifier list in the bound variable order is required')
    # Bind identifiers at the AST level; x1 never changes inside x10.
    symbols={native:S.Symbol(parent)for native,parent in zip(native_names,names)}
    def visit(node):
        if isinstance(node,ast.Constant)and type(node.value)is int:
            return S.Integer(node.value)
        if isinstance(node,ast.Name)and node.id in symbols:return symbols[node.id]
        if isinstance(node,ast.UnaryOp)and isinstance(node.op,(ast.UAdd,ast.USub)):
            value=visit(node.operand)
            return value if isinstance(node.op,ast.UAdd)else -value
        if isinstance(node,ast.BinOp):
            if isinstance(node.op,ast.Pow):
                # Native canonical monomials use literal nonnegative powers.
                if not isinstance(node.right,ast.Constant)or type(node.right.value)is not int or node.right.value<0:
                    raise ValueError('Nonnegative literal monomial exponent required')
                return visit(node.left)**node.right.value
            left,right=visit(node.left),visit(node.right)
            if isinstance(node.op,ast.Add):return left+right
            if isinstance(node.op,ast.Sub):return left-right
            if isinstance(node.op,ast.Mult):return left*right
            if isinstance(node.op,ast.Div):
                if not right.is_Rational or right==0:raise ValueError('Only a nonzero rational denominator is supported')
                return left/right
        raise ValueError('Unsupported native polynomial syntax')
    rows=[]
    for raw in text.split(','):
        if not raw.strip():raise ValueError('Missing native basis polynomial')
        try:node=ast.parse(raw.strip().replace('^','**'),mode='eval').body
        except SyntaxError as error:raise ValueError('Malformed native basis polynomial')from error
        polynomial=S.Poly(visit(node),*symbols.values(),domain=S.QQ)
        rows.append([[list(m),str(Fraction(c))]for m,c in sorted(polynomial.terms())if c])
    return rows

def replace_equations(parent, basis_text, *, stage_binding, native_names=None):
    """Replace equations after a separately checked exact same-ideal stage.

    stage_binding is immutable producer evidence supplied by the caller. This
    pure converter preserves all points, guards, selected embedding and original
    validation maps. Downstream association must check the evidence before use.
    """
    if not isinstance(stage_binding,dict)or not stage_binding:
        raise ValueError('Exact native stage binding required')
    document=json.loads(json.dumps(parent))
    old_producer=document.get('producer')
    if not isinstance(old_producer,dict):raise ValueError('Parent producer association required')
    document['equations']=parse_basis(basis_text,document['variables'],native_names=native_names)
    document['producer']={
        'kind':'trusted_native_exact_basis',
        'parent_input_sha256':digest(parent),
        'parent_producer':old_producer,
        'basis_text_sha256':sha256(basis_text.encode()).hexdigest(),
        'stage_binding':json.loads(json.dumps(stage_binding)),
        'native_identifier_map':list(zip(document['variables'] if native_names is None else native_names,document['variables'])),
        'adapter_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    return document

"""Implicit quadratic metric systems for checked LOCAL fold prefixes.

This exporter does not solve or classify a case. All original distance and
height equations remain, including singular fibers. Only proven nonzero
constant circle pivots are eliminated; variable pivots are never divided out.
"""
from hashlib import sha256
from itertools import combinations
from copy import deepcopy
import json
import sympy as S


class Unsupported(ValueError):pass


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def constant(value):
    value=S.sympify(value)
    if value.free_symbols or value.has(S.Float) or value.is_real is not True or value.is_algebraic is not True:
        raise Unsupported('An exact real algebraic constant is required')
    return S.simplify(value)


def constant_zero(value):
    value=constant(value)
    if value.is_Rational:return value==0
    # A nonzero constant term of the exact minimal polynomial proves nonzero;
    # no approximate comparison or guessed simplification is used as a pivot.
    z=S.Dummy('constant_root')
    return S.Poly(S.minpoly(value,z),z,domain=S.QQ).nth(0)==0


def metric_requirements(faces):
    from local_metric_formulas import chord_value
    records={}
    for fi,face in enumerate(faces):
        if len(face)<3 or len(set(face))!=len(face):raise ValueError('Invalid regular face')
        for i,j in combinations(range(len(face)),2):
            pair=tuple(sorted((face[i],face[j])));value=constant(chord_value(len(face),j-i))
            records.setdefault(pair,[]).append(dict(value=value,face=fi,positions=[i,j]))
    return records


def base_seed(faces,index,weighted=True):
    from local_metric_formulas import polygon
    face=faces[index];panel=polygon(len(face));h=S.simplify(S.sin(2*S.pi/len(face))) if weighted else S.Integer(1)
    if h.is_positive is not True:raise Unsupported('Seed scale not proved positive')
    points={v:(constant(x),constant(y/h),S.Integer(0))for v,(x,y)in zip(face,panel)}
    return points,(S.Integer(1),constant(h*h),S.Integer(1)),(S.Integer(1),h,S.Integer(1))


class Block:
    def __init__(self,seed_points,weights=(1,1,1)):
        self.points={v:tuple(constant(x)for x in p)for v,p in seed_points.items()}
        if any(len(p)!=3 for p in self.points.values()):raise ValueError('Three coordinate axes required')
        self.fixed=set(self.points);self.weights=tuple(constant(x)for x in weights)
        if len(self.weights)!=3 or any(w.is_positive is not True for w in self.weights):
            raise Unsupported('A fixed strictly positive diagonal metric is required')
        self.variables=[];self.equations=[];self.events=[];self.faces=None;self.plan=None;self.local_cut=None
        self.requirements={};self.scale=tuple(constant(S.sqrt(w))for w in self.weights)

    def coordinates(self,vertex,axes=(0,1,2)):
        if vertex in self.points:raise ValueError('A local vertex is already present')
        ordinal=len(self.events)
        values={axis:S.Symbol('v'+str(ordinal)+'_'+str(axis),real=True)for axis in axes}
        self.variables.extend(values.values());return values

    def squared(self,a,b):
        return S.expand(sum(w*(x-y)**2 for w,x,y in zip(self.weights,a,b)))

    def equation(self,expression,kind,provenance):
        expression=S.expand(expression)
        if expression.has(S.Float):raise Unsupported('Floating metric coefficient')
        if self.variables and S.Poly(expression,*self.variables,domain=S.EXRAW).total_degree()>2:
            raise Unsupported('Local metric block is not quadratic')
        self.equations.append(dict(expression=expression,kind=kind,provenance=provenance))

    def circle(self,vertex,anchors,radii,*,pivot_order=(0,1,2)):
        if len(anchors)!=2 or len(set(anchors))!=2 or not set(anchors)<=set(self.points):
            raise ValueError('Two distinct known circle labels required')
        if sorted(pivot_order)!=[0,1,2]:raise ValueError('Invalid coordinate pivot order')
        A,B=(self.points[a]for a in anchors);ra,rb=map(constant,radii)
        normal=tuple(S.expand(2*w*(b-a))for w,a,b in zip(self.weights,A,B))
        rhs=S.expand(ra-rb+sum(w*(b*b-a*a)for w,a,b in zip(self.weights,A,B)))
        fixed=set(anchors)<=self.fixed and not any(e.free_symbols for e in (*normal,rhs))
        pivot=next((i for i in pivot_order if not constant_zero(normal[i])),None)if fixed else None
        event=dict(kind='circle',vertex=vertex,anchors=list(anchors),radii=list(map(S.sstr,(ra,rb))),
                   fixed_seed_anchors=fixed,pivot=pivot,all_circle_points_retained=True)
        if pivot is None:
            variables=self.coordinates(vertex);point=tuple(variables[i]for i in range(3))
            for anchor,radius in zip(anchors,(ra,rb)):
                self.equation(self.squared(point,self.points[anchor])-radius,'circle_distance',dict(vertex=vertex,anchor=anchor))
            event['fallback']='original_two_spheres_no_variable_or_zero_pivot_division'
        else:
            variables=self.coordinates(vertex,tuple(i for i in range(3)if i!=pivot))
            point=[variables.get(i)for i in range(3)]
            point[pivot]=S.expand((rhs-sum(normal[i]*variables[i]for i in variables))/normal[pivot])
            point=tuple(point)
            self.equation(self.squared(point,A)-ra,'circle_quadric',dict(vertex=vertex,anchors=list(anchors)))
            event.update(pivot_value=S.sstr(normal[pivot]),difference_normal=list(map(S.sstr,normal)),
                         difference_rhs=S.sstr(rhs),eliminated_coordinate=pivot)
        self.points[vertex]=point;self.events.append(event);return point

    def sphere(self,vertex,anchors,radii,*,certificate=None):
        if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=set(self.points):
            raise ValueError('Three distinct known sphere labels required')
        radii=tuple(map(constant,radii))
        if len(radii)!=3:raise ValueError('Three original sphere radii required')
        coordinates=self.coordinates(vertex);point=tuple(coordinates[i]for i in range(3))
        for anchor,radius in zip(anchors,radii):
            self.equation(self.squared(point,self.points[anchor])-constant(radius),'sphere_distance',
                          dict(vertex=vertex,anchor=anchor))
        self.points[vertex]=point
        self.events.append(dict(kind='sphere',vertex=vertex,anchors=list(anchors),
            certificate=certificate,height_signs_tangencies_and_rank_drop_retained=True))
        return point

    def panel(self,face,anchors,index=None):
        from local_metric_formulas import affine_weights
        if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=set(face)&set(self.points):
            raise ValueError('Three known panel corners required')
        coefficients=affine_weights(len(face),tuple(face.index(v)for v in anchors))
        known=[self.points[a]for a in anchors]
        for v,coeff in zip(face,coefficients):
            coeff=tuple(constant(x)for x in coeff)
            point=tuple(S.expand(sum(c*p[i]for c,p in zip(coeff,known)))for i in range(3))
            if v in self.points:
                for axis,(x,y)in enumerate(zip(point,self.points[v])):
                    self.equation(x-y,'known_panel_coordinate',dict(face=index,vertex=v,axis=axis))
            else:self.points[v]=point
        self.events.append(dict(kind='panel',face=index,anchors=list(anchors),constant_affine_map=True))

    def chord(self,a,b,value,provenance=None):
        self.equation(self.squared(self.points[a],self.points[b])-constant(value),'original_chord',
                      dict(pair=[a,b],source=provenance))

    def check_assignment(self,values):
        if set(values)!=set(self.variables):raise ValueError('Incomplete local coordinate assignment')
        exact={v:constant(x)for v,x in values.items()}
        return all(constant_zero(e['expression'].subs(exact))for e in self.equations)

    def coefficient_system(self):
        from sympy.polys.rings import ring
        polys=[S.Poly(e['expression'],*self.variables,domain=S.EXRAW)for e in self.equations]
        point_polys={v:[S.Poly(x,*self.variables,domain=S.EXRAW)for x in pt]for v,pt in self.points.items()}
        # Exact immutable-expression keys preserve first occurrence. This
        # per-call table caches only successful normalization/conversion;
        # the original field generator order and raw conversion inputs stay.
        raw=dict.fromkeys(c for p in polys+[p for row in point_polys.values()for p in row]for c in p.coeffs())
        normalized={c:constant(c)for c in raw}
        extensions=sorted({c for c in normalized.values()if not c.is_Rational},key=S.default_sort_key)
        field=S.QQ.algebraic_field(*extensions)if extensions else S.QQ
        converted={c:field.from_sympy(c)for c in raw}
        R=ring(tuple(self.variables),field)[0]
        def convert(p):return R.from_dict({m:converted[c]for m,c in p.terms()})
        return dict(field=field,ring=R,original_variables=list(self.variables),variables=list(self.variables),
                    equations=[convert(p)for p in polys],guards=[],
                    points={v:tuple(convert(p)for p in row)for v,row in point_polys.items()},
                    eliminated=[],free=list(self.variables))

    def encode(self,*,source_sha256):
        if not isinstance(source_sha256,str)or len(source_sha256)!=64 or any(c not in '0123456789abcdef'for c in source_sha256):raise ValueError('Caller source SHA256 required')
        seed=[[v,list(map(S.sstr,self.points[v]))]for v in sorted(self.fixed)]
        return dict(schema='native-local-metric-block-v1',source_sha256=source_sha256,
            input_sha256=digest(self.faces)if self.faces is not None else None,
            plan_sha256=digest(self.plan)if self.plan is not None else None,
            input_faces=deepcopy(self.faces),input_plan=deepcopy(self.plan),local_cut=deepcopy(self.local_cut),seed_points=seed,
            seed_sha256=digest(seed),seed_coverage='One supplied fixed seed only; caller must cover every finite seed.',
            variables=list(map(str,self.variables)),weights=list(map(S.sstr,self.weights)),
            euclidean_scale=list(map(S.sstr,self.scale)),fixed_labels=sorted(self.fixed),known_labels=sorted(self.points),
            deferred_labels=sorted(set().union(*map(set,self.faces))-set(self.points))if self.faces else [],
            points=[[v,list(map(S.sstr,p))]for v,p in sorted(self.points.items())],events=deepcopy(self.events),
            equations=[dict(deepcopy(e),expression=S.sstr(e['expression']))for e in self.equations],
            completion=dict(local_system_solved=False,realization_enumeration_complete=False),
            scope='Necessary local metric prefix only. Every seed, real root/component and full reconstruction remains required; no counts or admissibility claim.')


def compile_local(faces,plan,segment_index,stage,*,seed_points=None,weights=None,scale=None):
    """Compile one fixed seed of a checked circle/hinged-panel local prefix."""
    import structural,symbolic_plan
    faces=deepcopy(faces);plan=deepcopy(plan)
    if plan.get('parameter_count',len(plan['segments']))!=len(plan['segments']):raise ValueError('Parameter count mismatch')
    if not 0<=segment_index<len(plan['segments']):raise ValueError('Invalid local segment')
    if not 0<=stage<=len(plan['segments'][segment_index]['tail']['steps']):raise ValueError('Invalid local stage')
    data=structural.prepare(faces);seed=plan['seed'];face_hash=digest(faces)
    if seed.get('input_face_sha256',face_hash)!=face_hash:raise ValueError('Seed belongs to another input')
    _,known=symbolic_plan.lower_steps(faces,seed['steps'],set(faces[seed['base_face']]),data)
    if known!=set(seed['reached']):raise ValueError('Seed label coverage mismatch')
    if seed_points is None:
        if seed['steps']:raise Unsupported('Every exact finite seed branch must be supplied separately')
        seed_points,weights,scale=base_seed(faces,seed['base_face'])
    if set(seed_points)!=known:raise ValueError('Supplied exact seed has different known labels')
    block=Block(seed_points,weights or (1,1,1))
    if scale is not None:
        scale=tuple(map(constant,scale))
        if len(scale)!=3 or any(x.is_positive is not True or not constant_zero(x*x-w)for x,w in zip(scale,block.weights)):
            raise ValueError('Euclidean reconstruction scale differs from fixed metric')
        block.scale=scale
    block.faces=faces;block.plan=plan;block.local_cut=dict(segment_index=segment_index,stage=stage)
    block.requirements=metric_requirements(faces)
    for pair,rows in block.requirements.items():
        if set(pair)<=known:
            for row in rows:
                if not constant_zero(block.squared(*(block.points[v]for v in pair))-row['value']):
                    raise ValueError('Supplied seed violates an original chord')
    def radius(v,a):
        rows=block.requirements.get(tuple(sorted((v,a))))
        if not rows:raise ValueError('Missing original input distance')
        return rows[0]['value']
    for index,segment in enumerate(plan['segments'][:segment_index+1]):
        parameter=segment['parameter']
        if parameter['kind']=='circle':
            v=parameter['vertex'];anchors=parameter['anchors']
            if set(parameter['added'])!={v}:raise ValueError('Circle label mismatch')
            block.circle(v,anchors,[radius(v,a)for a in anchors])
        elif parameter['kind']=='hinged_face':
            fi=parameter['face']
            if type(fi)is not int or not 0<=fi<len(faces):raise ValueError('Invalid hinge face')
            face=faces[fi];anchors=parameter['anchors']
            if len(anchors)!=2 or len(set(anchors))!=2 or set(face)&set(block.points)!=set(anchors):
                raise ValueError('Hinged panel requires exactly its two known edge anchors')
            a,b=anchors;j=face.index(a)
            if face[(j+1)%len(face)]!=b:raise ValueError('Invalid directed hinge edge')
            if set(parameter['added'])!=set(face)-set(block.points):raise ValueError('Hinged panel label mismatch')
            # Three consecutive regular corners determine the entire panel by
            # constant affine interpolation. The third corner retains its
            # complete implicit two-sphere circle, including both fold senses.
            v=face[(j+2)%len(face)]
            block.circle(v,anchors,[radius(v,x)for x in anchors])
            block.events[-1]['hinged_face_parameter']=dict(face=fi,anchors=list(anchors),circle_vertex=v)
            block.panel(face,[a,b,v],fi)
            block.events[-1]['hinged_face_parameter']=True
        else:raise Unsupported('This exporter requires circle or hinged-face parameters')
        steps=segment['tail']['steps']if index<segment_index else segment['tail']['steps'][:stage]
        lowered,reached=symbolic_plan.lower_steps(faces,steps,set(block.points),data)
        for step in lowered:
            if step['kind']=='sphere':block.sphere(step['vertex'],step['anchors'],
                [radius(step['vertex'],a)for a in step['anchors']],certificate=step['noncollinearity'])
            else:block.panel(faces[step['face']],step['anchors'],step['face'])
        if set(block.points)!=reached:raise ValueError('Local lowering lost labels')
        if index<segment_index and reached!=set(segment['tail']['reached']):raise ValueError('Intermediate reach mismatch')
    # All known original pairs are retained, including multiple provenances and
    # any contradictory prescribed values. Constant zero rows are recorded too.
    for pair,rows in block.requirements.items():
        if set(pair)<=set(block.points):
            for row in rows:block.chord(*pair,row['value'],dict(face=row['face'],positions=row['positions']))
    return block


def restore_block(data,*,source_sha256):
    """Restore a caller-verified immutable block; do not repeat geometry.

    The coordinator must first validate the artifact's bytes and full input/
    source association. This is a codec, not an untrusted mathematical checker.
    """
    if data.get('schema')!='native-local-metric-block-v1'or data.get('source_sha256')!=source_sha256:
        raise ValueError('Changed local metric block source/schema')
    if data.get('input_sha256')!=digest(data['input_faces'])or data.get('plan_sha256')!=digest(data['input_plan']):
        raise ValueError('Changed block input/plan association')
    if data.get('seed_sha256')!=digest(data['seed_points']):raise ValueError('Changed block seed')
    names=data['variables']
    if not isinstance(names,list)or any(not isinstance(n,str)or not n.isidentifier()for n in names)or len(set(names))!=len(names):
        raise ValueError('Malformed stored variable order')
    symbols={n:S.Symbol(n,real=True)for n in names}
    def expression(text):
        value=S.sympify(text,locals=symbols)
        if value.has(S.Float)or not value.free_symbols<=set(symbols.values()):raise ValueError('Malformed exact block expression')
        return value
    seed={v:tuple(constant(x)for x in pt)for v,pt in data['seed_points']}
    if len(seed)!=len(data['seed_points'])or sorted(seed)!=data['fixed_labels']:raise ValueError('Changed fixed seed labels')
    block=Block(seed,data['weights']);block.scale=tuple(constant(x)for x in data['euclidean_scale'])
    if len(block.scale)!=3 or any(x.is_positive is not True or not constant_zero(x*x-w)for x,w in zip(block.scale,block.weights)):
        raise ValueError('Changed Euclidean reconstruction scale')
    block.variables=list(symbols.values());block.points={v:tuple(expression(x)for x in pt)for v,pt in data['points']}
    if (len(block.points)!=len(data['points'])or sorted(block.points)!=data['known_labels']
        or any(len(pt)!=3 for pt in block.points.values())or not set(seed)<=set(block.points)):
        raise ValueError('Changed block coordinate labels')
    if any(block.points[v]!=seed[v]for v in seed):raise ValueError('Changed fixed seed coordinates')
    block.faces=deepcopy(data['input_faces']);block.plan=deepcopy(data['input_plan']);block.local_cut=deepcopy(data['local_cut'])
    block.events=deepcopy(data['events']);block.equations=[]
    for row in data['equations']:
        block.equation(expression(row['expression']),row['kind'],deepcopy(row['provenance']))
    block.requirements=metric_requirements(block.faces)
    if block.encode(source_sha256=source_sha256)!=data:raise ValueError('Stored block does not roundtrip exactly')
    return block


# These four data-only encoders preserve the reviewed sparse-export convention.
def coefficient(field,value):return [str(value)]if field.is_QQ else list(map(str,value.to_list()))


def sparse(field,polynomial,active=None):
    active=list(range(polynomial.ring.ngens))if active is None else list(active)
    removed=set(range(polynomial.ring.ngens))-set(active)
    if any(m[i]for m in polynomial for i in removed):raise ValueError('Eliminated coordinate remains')
    return [[list(m[i]for i in active),coefficient(field,c)]for m,c in sorted(polynomial.items())]


def field_info(field):
    return dict(domain=str(field),degree=1 if field.is_QQ else field.mod.degree(),
        selected_generator=None if field.is_QQ else S.sstr(field.ext.as_expr()),
        minimal_polynomial=None if field.is_QQ else S.sstr(field.ext.minpoly.as_expr()),
        coefficient_encoding='Single QQ coefficient, or descending ANP coefficients in the saved selected generator')


def stats(polynomials):
    degrees=[max((sum(m)for m in p),default=0)for p in polynomials]
    return dict(rows=len(polynomials),nonzero_rows=sum(bool(p)for p in polynomials),terms=sum(len(p)for p in polynomials),
        maximum_terms=max(map(len,polynomials),default=0),maximum_total_degree=max(degrees,default=0),
        degree_histogram={str(d):degrees.count(d)for d in sorted(set(degrees))})


def coefficient_basis(field):
    """Exact ANP basis, including the selected primitive, not just its modulus."""
    return dict(schema='native-coefficient-basis-v1',order='descending',
        degree=1 if field.is_QQ else field.mod.degree(),
        modulus=None if field.is_QQ else list(map(str,field.mod.to_list())),
        primitive_srepr=None if field.is_QQ else S.srepr(field.ext.as_expr()))


def coefficient_data(block,system,*,source_sha256):
    """Original exact rows/maps, including duplicate and constant-zero rows."""
    if system.get('guards',[]):raise Unsupported('Coefficient checkpoint requires the unguarded initial block')
    if list(system['variables'])!=block.variables or len(system['equations'])!=len(block.equations):
        raise ValueError('Coefficient system and original block disagree')
    if set(system['points'])!=set(block.points):raise ValueError('Lost original point map')
    if not isinstance(source_sha256,str)or len(source_sha256)!=64 or any(c not in '0123456789abcdef'for c in source_sha256):
        raise ValueError('Caller source SHA256 required')
    K=system['field']
    return dict(schema='native-local-metric-coefficients-v1',source_sha256=source_sha256,
        field_basis=coefficient_basis(K),field=field_info(K),variables=list(map(str,system['variables'])),guards=[],
        equations=[dict(index=i,kind=block.equations[i]['kind'],provenance=deepcopy(block.equations[i]['provenance']),
                        terms=sparse(K,p))for i,p in enumerate(system['equations'])],
        points=[[v,[sparse(K,p)for p in pt]]for v,pt in sorted(system['points'].items())],stats=stats(system['equations']))


def restore_coefficient_system(original,*,source_sha256):
    """Hydrate caller-verified coefficient bytes without coefficient discovery.

    The caller must validate the immutable artifact/input/source binding first.
    A saved (minimal polynomial, selected primitive) pair takes SymPy's direct
    AlgebraicNumber tuple path. This recreates a domain object; it does not run
    primitive_element, field_isomorphism or expression-to-field conversion.
    """
    from fractions import Fraction
    from sympy.polys.rings import ring
    if (original.get('schema')!='native-local-metric-coefficients-v1'
        or original.get('source_sha256')!=source_sha256
        or not isinstance(source_sha256,str)or len(source_sha256)!=64
        or any(c not in '0123456789abcdef'for c in source_sha256)):
        raise ValueError('Changed coefficient source/schema')
    if original.get('guards')!=[]:raise Unsupported('Coefficient checkpoint does not support guards')
    names=original['variables']
    if (not isinstance(names,list)or not names or any(not isinstance(n,str)or not n.isidentifier()for n in names)
        or len(set(names))!=len(names)):
        raise ValueError('Malformed coefficient variable order')
    info,basis=original['field'],original['field_basis']
    degree=info.get('degree')
    if type(degree)is not int or degree<1:raise ValueError('Malformed coefficient field degree')
    def rational(text):
        if not isinstance(text,str):raise ValueError('Exact rational coefficient text required')
        value=Fraction(text)
        if str(value)!=text:raise ValueError('Noncanonical rational coefficient')
        return S.QQ(value.numerator,value.denominator)
    if degree==1:
        K=S.QQ
    else:
        modulus=basis.get('modulus')
        if not isinstance(modulus,list)or len(modulus)!=degree+1:raise ValueError('Changed coefficient modulus')
        coefficients=[rational(c)for c in modulus]
        if not coefficients[0]:raise ValueError('Zero coefficient modulus leader')
        generator=S.sympify(info['selected_generator'])
        if (generator.free_symbols or generator.has(S.Float)or generator.is_real is not True
            or S.srepr(generator)!=basis.get('primitive_srepr')):
            raise ValueError('Changed selected coefficient primitive')
        minimal=S.Poly.from_list(coefficients,S.Symbol('_x'),domain=S.QQ)
        K=S.QQ.algebraic_field((minimal,generator))
    if field_info(K)!=info or coefficient_basis(K)!=basis:
        raise ValueError('Changed coefficient field/basis descriptor')
    variables=[S.Symbol(n,real=True)for n in names];R=ring(tuple(variables),K)[0]
    def polynomial(terms):
        if not isinstance(terms,list):raise ValueError('Sparse coefficient rows required')
        out={};previous=None
        for term in terms:
            if not isinstance(term,list)or len(term)!=2:raise ValueError('Malformed coefficient term')
            monomial,coeff=term
            if (not isinstance(monomial,list)or len(monomial)!=len(names)
                or any(type(e)is not int or e<0 for e in monomial)):
                raise ValueError('Changed coefficient monomial order')
            key=tuple(monomial)
            if previous is not None and key<=previous:raise ValueError('Sorted unique coefficient monomials required')
            previous=key
            if not isinstance(coeff,list)or not 1<=len(coeff)<=degree:raise ValueError('Malformed ANP coefficient')
            native=[rational(c)for c in coeff]
            if not native[0]:raise ValueError('Noncanonical zero coefficient')
            out[key]=native[0]if K.is_QQ else K.new(native)
        return R.from_dict(out)
    rows=original['equations'];equations=[]
    if not isinstance(rows,list):raise ValueError('Original coefficient equations required')
    for index,row in enumerate(rows):
        if row.get('index')!=index or not {'kind','provenance','terms'}<=set(row):raise ValueError('Changed coefficient row association')
        equations.append(polynomial(row['terms']))
    points={}
    for label,point in original['points']:
        if label in points or not isinstance(point,list)or len(point)!=3:raise ValueError('Changed coefficient point map')
        points[label]=tuple(polynomial(p)for p in point)
    if stats(equations)!=original['stats']:raise ValueError('Changed coefficient statistics')
    return dict(field=K,ring=R,original_variables=list(variables),variables=variables,
                equations=equations,guards=[],points=points,eliminated=[],free=list(variables))


def selected_embedding(field,theta='coefficient_theta',*,exact_scalar):
    """Isolate the existing primitive using the caller's exact scalar adapter.

    exact_scalar(SymPy expression) must prove all constant conversion guards and
    return an ordered exact real scalar supporting subtraction and .sign(). The
    same selected caller arithmetic is required; no runtime is imported here.
    """
    if field.is_QQ:return None
    if not isinstance(theta,str)or not theta.isidentifier():raise ValueError('Coefficient identifier required')
    theta=S.Symbol(theta,real=True)
    scalar=exact_scalar(field.ext.as_expr());minimal=S.Poly(field.ext.minpoly);selected=[]
    for (lo,hi),multiplicity in minimal.intervals(eps=S.Rational(1,100)):
        low=exact_scalar(lo);high=exact_scalar(hi)
        if (scalar-low).sign()>0 and (high-scalar).sign()>0:selected.append((lo,hi))
    if len(selected)!=1:raise ValueError('Coefficient embedding not uniquely isolated')
    lo,hi=selected[0]
    return dict(variable=str(theta),minimal_polynomial=S.sstr(minimal.as_expr().subs(minimal.gen,theta)),
        selected_expression=S.sstr(field.ext.as_expr()),interval=[str(lo),str(hi)],degree=minimal.degree())


def reconstruction_data(block,system,reduced,*,original_system_sha256,embedding):
    """Serialize a completed exact constant-row stage; coordinator owns bytes."""
    if (not isinstance(original_system_sha256,str)or len(original_system_sha256)!=64
        or any(c not in '0123456789abcdef'for c in original_system_sha256)):
        raise ValueError('Original coefficient artifact byte SHA256 required')
    K=system['field'];active=reduced['active'];names=list(map(str,system['variables']))
    if (not isinstance(active,list)or active!=sorted(set(active))
        or any(type(i)is not int or not 0<=i<len(names)for i in active)
        or len(reduced['reconstruction'])!=len(names)or set(reduced['points'])!=set(block.points)):
        raise ValueError('Incomplete reduced scalar/point reconstruction')
    if (embedding is None)!=K.is_QQ:raise ValueError('Selected coefficient embedding required')
    if embedding is not None and embedding['variable']in names:raise ValueError('Coefficient variable collision')
    if embedding is not None:
        theta=S.Symbol(embedding['variable'],real=True);minimal=S.Poly(K.ext.minpoly)
        if (embedding.get('degree')!=minimal.degree()or embedding.get('selected_expression')!=S.sstr(K.ext.as_expr())
            or embedding.get('minimal_polynomial')!=S.sstr(minimal.as_expr().subs(minimal.gen,theta))):
            raise ValueError('Embedding descriptor differs from the existing coefficient field')
    return dict(field=field_info(K),original_variables=names,variables=[names[i]for i in active],
        native_variables=[names[i]for i in active],active_indices=list(active),
        equations=[sparse(K,p,active)for p in reduced['equations']],
        original_scalar_map=[sparse(K,p,active)for p in reduced['reconstruction']],
        point_map=[[v,[sparse(K,p,active)for p in pt]]for v,pt in sorted(reduced['points'].items())],
        elimination_steps=[dict(variable=s['variable'],coefficient=coefficient(K,s['coefficient']),
            replacement_in_original_ring=sparse(K,s['replacement']),constraint_in_original_ring=sparse(K,s['constraint']),
            rowspace_rank=s['rowspace_rank'])for s in reduced['steps']],
        stats=stats(reduced['equations']),inconsistent_by_constant_rows=reduced['inconsistent'],
        euclidean_scale=list(map(S.sstr,block.scale)),selected_real_embedding=deepcopy(embedding),
        original_system_sha256=original_system_sha256)

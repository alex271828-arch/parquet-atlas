"""Certify selected dependent-construction roots in a full metric model.

Global parameter coverage belongs to dependent_solver. This module proves
one local metric root and retains an enclosure containing the entire input
construction cell, so a separately certified scalar root is the same root.
No numerical residual or overlap alone is used as an equality certificate.
"""
from itertools import combinations
import sympy as S
from sympy.polys.matrices import DomainMatrix
from flint import arb,ctx

from srp_realizer._island_support.srp_exact.arithmetic import ExactArithmetic,Undecided
from srp_realizer._island_support.srp_exact.circle_circuit import compile_circle_circuit,_affine_completion_schedule
from srp_realizer._island_support.srp_exact.metric_propagation import face_chord_constraints
from .finite_algebra import original_model
from .implicit import make_points,context_for


def compile_local_chart(faces,fixed,arithmetic):
    """Represent every vertex for local certification, with no projection.

    Global elimination budgets do not apply to a selected root's local
    Krawczyk system. Circle frames remove fixed two-sphere linear equations;
    every other free vertex has unrestricted Cartesian coordinates, unless
    constant regular-polygon affine identities already represent it. These
    are coordinate choices, never geometric branches or rigidity assertions.
    All original face constraints are subsequently restored by original_model.
    """
    faces=[list(face) for face in faces]
    selected={v for face in faces for v in face}
    if not set(fixed)<=selected:
        raise ValueError('Fixed recovery labels absent from the selected region')
    adjacent={v:set() for v in selected}
    for row in face_chord_constraints(faces,selected):
        u,v=row['vertices'];adjacent[u].add(v);adjacent[v].add(u)
    circles=set()
    for vertex in sorted(selected-set(fixed)):
        for left,right in combinations(sorted(adjacent[vertex]&set(fixed)),2):
            delta=arithmetic.sub(fixed[right],fixed[left])
            if arithmetic.sign(arithmetic.dot(delta,delta))>0:
                circles.add(vertex);break
    _,represented=_affine_completion_schedule(faces,selected,set(fixed)|circles)
    cartesian=[]
    while represented!=selected:
        choices=[]
        for vertex in sorted(selected-represented):
            _,after=_affine_completion_schedule(faces,selected,represented|{vertex})
            choices.append((-len(after-represented),-len(adjacent[vertex]&represented),vertex,after))
        _,_,vertex,represented=min(choices,key=lambda row:row[:3])
        cartesian.append(vertex)
    compiled=compile_circle_circuit(faces,fixed,
        dict(placed_vertices=sorted(selected),face_indices=list(range(len(faces)))),arithmetic,
        cartesian_vertices=cartesian,affine_completion=True,anchored_cartesian_frame=True)
    if compiled['status']!='compiled':
        return compiled
    if set(compiled['points'])!=selected or compiled['recovery'] or compiled['projected_vertices']:
        raise Undecided('The local metric chart did not represent every selected vertex')
    compiled.update(full_faces=faces,full_placed_vertices=sorted(selected),deferred_vertices=[],
        local_chart=True,global_elimination_performed=False,
        chart_selection=dict(method='Complete local affine coordinate chart',
                             cartesian_vertices=cartesian,variable_limit=None))
    return compiled


class RecoveryModel:
    def __init__(self,plan,*,precision=256):
        self.plan=plan;self.precision=int(precision)
        fixed={int(v):tuple(p) for v,p in plan['fixed_points'].items()}
        faces=plan['faces']
        arithmetic=ExactArithmetic(precision=self.precision)
        compiled=compile_local_chart(faces,fixed,arithmetic)
        if compiled['status']!='compiled':
            raise Undecided('Full metric recovery chart unavailable: '+compiled.get('reason',compiled['status']))
        self.model=original_model(compiled)
        self.chart_proof=compiled['chart_selection']
        model=self.model;variables=model['variables'];domain=model['coefficient_domain']
        if len(model['equations'])!=len(variables) or not variables:
            raise Undecided('Full metric recovery equations are not a nonempty square system')
        if not model['equation_span_preserved']:
            raise Undecided('Original metric equation span has not been preserved')
        n=len(variables);zero=(0,)*n;units=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        labels=[];rows=[];offsets=[]
        for vertex,coordinates in sorted(model['coordinate_polynomials'].items()):
            for axis,polynomial in enumerate(coordinates):
                if polynomial.total_degree()>1:
                    raise Undecided('Metric-chart coordinates are not affine in the defining variables')
                terms=polynomial.rep.to_dict()
                row=[terms.get(m,domain.zero) for m in units]
                if any(row):
                    labels.append((vertex,axis));rows.append(row);offsets.append(terms.get(zero,domain.zero))
        matrix=DomainMatrix(rows,(len(rows),n),domain)
        _,pivots=matrix.transpose().rref()
        if len(pivots)!=n:
            raise Undecided('Metric-chart coordinate map does not have exact full column rank')
        chosen=[rows[i] for i in pivots]
        inverse=DomainMatrix(chosen,(n,n),domain).inv().to_list()
        self.selected_rows=[labels[i] for i in pivots]
        self.exact_inverse=inverse;self.exact_offsets=[offsets[i] for i in pivots]
        self.domain=domain;self.arithmetic=arithmetic

    def variable_box(self,point_bounds):
        """An outward enclosure of every chart variable from all input points."""
        a=self.arithmetic;domain=self.domain
        rhs=[]
        for (vertex,axis),offset in zip(self.selected_rows,self.exact_offsets):
            coordinate=point_bounds[vertex][axis]
            if not isinstance(coordinate,arb) or not coordinate.is_finite():
                raise Undecided('Metric recovery requires finite outward coordinate enclosures')
            rhs.append(coordinate-a.ball(domain.to_sympy(offset)))
        return [sum((a.ball(domain.to_sympy(coefficient))*value
                     for coefficient,value in zip(row,rhs)),arb(0))
                for row in self.exact_inverse]

    def recover(self,point_bounds,*,metadata=None):
        """Return one certified lazy metric placement, or explicit unresolved.

        Input bounds must enclose every construction point over the scalar
        root cell. A certificate of scalar-root existence is supplied by the
        caller; this method independently establishes a unique metric root
        in a box containing all of those coordinates after exact inversion.
        """
        previous=ctx.prec;ctx.prec=self.precision
        try:
            box=self.variable_box(point_bounds)
            attempts=[]
            for inflation in (2,4,16):
                initial=[v.mid()+arb(0,inflation*v.rad()+arb('1e-35')*(1+abs(v.mid()))) for v in box]
                if not all(outer.contains(inner) for outer,inner in zip(initial,box)):
                    raise Undecided('Inflated recovery box failed to contain the full construction cell')
                proof=dict(method='Exact affine coordinate inversion and full-metric Krawczyk certification',
                    variables=len(self.model['variables']),equations=len(self.model['equations']),
                    original_equations=self.model['original_equation_count'],
                    all_original_equations_in_span=True,
                    exact_affine_inverse_rank=len(self.model['variables']),
                    selected_coordinate_rows=[list(row) for row in self.selected_rows],
                    full_input_cell_variable_box_contained=True,
                    initial_variable_box=[x.str(80) for x in initial],
                    mapped_input_variable_box=[x.str(80) for x in box],
                    inflation=inflation,scalar_root_existence_supplied_separately=True)
                try:
                    points=make_points(self.model['variables'],self.model['equations'],
                        self.model['points'],initial,precision=self.precision,
                        metadata=dict(metadata or {},dependent_recovery=proof))
                except (Undecided,ValueError,ZeroDivisionError,ArithmeticError) as error:
                    attempts.append(dict(inflation=inflation,reason=str(error)));continue
                context=context_for(points)
                proof['root_certification']=context.certification
                return dict(status='certified',points=points,proof=proof,
                    global_coverage_asserted=False,geometry_certified=False)
            return dict(status='unresolved',points={},reason='Full metric root certification failed',attempts=attempts)
        except (Undecided,ValueError,KeyError,ZeroDivisionError,ArithmeticError) as error:
            return dict(status='unresolved',points={},reason=str(error))
        finally:ctx.prec=previous

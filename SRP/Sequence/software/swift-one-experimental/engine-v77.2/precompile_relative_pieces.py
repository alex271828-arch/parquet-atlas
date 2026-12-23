"""Cancel shared regular-panel pieces before enclosing a vertex difference.

Seed, hinge, sphere and contact points are independent geometric atoms. A new
panel point is an exact affine combination of existing atoms. These identities
hold for every admissible original body, independently of the finite signs.
Only vector expressions change; no point, branch, or parameter is discarded.
"""
from itertools import combinations

SCHEMA='original-panel-relative-pieces-v1'


def panel(forms,anchors,coefficients,*,one,zero):
    """Extend exact forms, retaining any already established point identity."""
    a,b,c=anchors
    for vertex,(x,y) in coefficients:
        if vertex in forms:continue
        terms={}
        for anchor,weight in ((a,one-x-y),(b,x),(c,y)):
            for atom,coefficient in forms[anchor].items():
                terms[atom]=terms.get(atom,zero)+weight*coefficient
        forms[vertex]={atom:coefficient for atom,coefficient in terms.items()if coefficient}


def prepare(forms,*,zero,enclose,check_deadline):
    """Perform coefficient cancellation exactly, once before cell evaluation."""
    differences=[]
    for a,b in combinations(sorted(forms),2):
        check_deadline()
        left,right=forms[a],forms[b]
        if not set(left)&set(right):continue
        terms=dict(left)
        for atom,coefficient in right.items():terms[atom]=terms.get(atom,zero)-coefficient
        terms={atom:coefficient for atom,coefficient in terms.items()if coefficient}
        differences.append(dict(pair=[a,b],terms=[[atom,enclose(coefficient)]for atom,coefficient in sorted(terms.items())]))
    return dict(schema=SCHEMA,forms=[[v,[[atom,coefficient.text()]for atom,coefficient in sorted(form.items())]]
        for v,form in sorted(forms.items())],differences=differences)


class Geometry:
    """Evaluation-local adapter; no global geometry operation is replaced."""
    def __init__(self,base,document,*,scalar,intersection,range_of):
        if document.get('schema')!=SCHEMA:raise ValueError('Unknown relative-panel representation')
        self.base=base;self.scalar=scalar;self.intersection=intersection;self.range_of=range_of
        self.bank={tuple(record['pair']):record['terms']for record in document['differences']}
        self.constants={};self.zero=scalar(['0','0'])
        self.statistics=dict(attempts=0,cache_hits=0,strict_component_improvements=0,rounding_fallbacks=0)
        self.set_points({})

    def __getattr__(self,name):return getattr(self.base,name)

    def set_points(self,points):
        # Values depend on the current branch and on retained intersections.
        # Clearing both identities and results also prevents stale id reuse.
        self.points=dict(points);self.labels={};ambiguous=set();self.cache={}
        for vertex,point in points.items():
            identity=id(point)
            if identity in self.labels:ambiguous.add(identity)
            else:self.labels[identity]=vertex
        # A shared tuple object is not a proof that two vertex labels agree.
        # Such aliases have no unambiguous original-panel identity to use.
        for identity in ambiguous:self.labels.pop(identity,None)

    def sub(self,left,right):
        ordinary=self.base.sub(left,right)
        a,b=self.labels.get(id(left)),self.labels.get(id(right))
        if a is None or b is None or a==b:return ordinary
        key=tuple(sorted((a,b)));terms=self.bank.get(key)
        if terms is None or any(atom not in self.points for atom,_ in terms):return ordinary
        self.statistics['attempts']+=1
        if key in self.cache:
            self.statistics['cache_hits']+=1;candidate=self.cache[key]
        else:
            if key not in self.constants:self.constants[key]=[(atom,self.scalar(bound))for atom,bound in terms]
            candidate=tuple(sum((self.points[atom][axis]*coefficient
                for atom,coefficient in self.constants[key]),self.zero)for axis in range(3))
            self.cache[key]=candidate
        if a>b:candidate=tuple(-x for x in candidate)
        narrowed=[]
        for old,new in zip(ordinary,candidate):
            # Keep the NEW affine expression: intersecting into the old one
            # would retain the very independent remainders just cancelled.
            value=self.intersection(new,self.range_of(old))
            if value is None or not self.range_of(old).contains(self.range_of(value)):
                # Arb ball-radius rounding can slightly widen one endpoint.
                # An optional representation change must never do that.
                self.statistics['rounding_fallbacks']+=1;value=old
            elif not self.range_of(value).contains(self.range_of(old)):
                self.statistics['strict_component_improvements']+=1
            narrowed.append(value)
        return tuple(narrowed)

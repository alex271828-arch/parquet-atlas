"""Tiny prototype: source-generated regular-polygon constants in one real field.

No block compiler/solver integration. Only canonical weighted base seeds are
covered. Euclidean rescaling and arbitrary supplied seed constants are separate.
"""
from functools import lru_cache
import sympy as S
from sympy.polys.numberfields import primitive_element


class Unsupported(ValueError):pass


def valid_size(n):
    if type(n)is not int or n<3:raise ValueError('Ordinary regular polygon size >=3 required')
    return n


class PolygonField:
    @classmethod
    def from_images(cls,sizes,field,images):
        """Restore a caller-bound source table in an already hydrated K.

        The caller checks the producer/artifact/selected-basis association.
        This does not discover a primitive or verify a new cosine identity.
        """
        sizes=tuple(sorted(set(valid_size(n)for n in sizes)))
        if (not sizes or not field.is_Field or not field.is_Exact
            or set(images)!=set(sizes)):
            raise ValueError('Complete exact input-cosine table required')
        for value in images.values():
            if not field.of_type(value):raise ValueError('Native input-cosine image required')
            if not field.is_QQ and(value.mod!=field.mod.to_list()or value.dom!=field.dom):
                raise ValueError('Input-cosine image belongs to a different field')
        obj=cls.__new__(cls);obj.sizes=sizes;obj.K=field
        obj.cosines=dict(images);obj.primitive_calls=0
        # These diagnostic first-construction attributes are not needed by the
        # recurrence arithmetic. No symbolic cosine evaluation occurs here.
        obj.expressions={};obj.generator_images={}
        return obj

    def __init__(self,sizes):
        sizes=tuple(sorted(set(valid_size(n)for n in sizes)))
        if not sizes:raise ValueError('At least one polygon size required')
        self.sizes=sizes
        self.expressions={n:S.cos(2*S.pi/n)for n in sizes}
        extension=[self.expressions[n]for n in sizes if not self.expressions[n].is_Rational]
        self.primitive_calls=int(bool(extension))
        if extension:
            polynomial,combination,representations=primitive_element(extension,ex=True,polys=True)
            if len(combination)!=len(extension)or len(representations)!=len(extension):
                raise Unsupported('Incomplete primitive-element representation association')
            theta=S.Add(*(a*c for a,c in zip(combination,extension)))
            # The trusted primitive_element call supplies modulus, actual
            # selected root expression and each input's descending ANP image.
            self.K=S.QQ.algebraic_field((polynomial,theta))
            if self.K.ext.as_expr()!=theta:raise Unsupported('Selected primitive expression changed')
            if self.K.mod.to_list()!=[self.rational(c)for c in polynomial.all_coeffs()]:
                raise Unsupported('Selected primitive modulus changed')
            self.generator_images={c:self.K.new([self.rational(q)for q in r])for c,r in zip(extension,representations)}
        else:
            self.K=S.QQ;self.generator_images={}
        self.cosines={n:self.q(c)if c.is_Rational else self.generator_images[c]for n,c in self.expressions.items()}

    @staticmethod
    def rational(c):
        c=S.sympify(c)
        if not c.is_Rational:raise Unsupported('Only exact rational scalar conversion is supported')
        return S.QQ(int(c.p),int(c.q))

    def q(self,c):
        value=self.rational(c)
        return value if self.K.is_QQ else self.K.new([value])

    def degree(self):return 1 if self.K.is_QQ else self.K.mod.degree()

    def cosine(self,n):
        valid_size(n)
        if n not in self.cosines:raise Unsupported('Polygon size is outside the bound input field')
        return self.cosines[n]

    @lru_cache(None)
    def trigonometric_rows(self,n):
        """cos(k theta), sin(k theta)/sin(theta), k=0,...,n-1."""
        c=self.cosine(n);one=self.K.one;zero=self.K.zero
        C=[one,c];R=[zero,one]
        for k in range(2,n):
            C.append(2*c*C[-1]-C[-2]);R.append(2*c*R[-1]-R[-2])
        return tuple(C),tuple(R)

    @lru_cache(None)
    def polygon(self,n):
        """Reference corner (x,y/sin(theta)), entirely in K."""
        C,R=self.trigonometric_rows(n);x=y=self.K.zero;points=[]
        for j in range(n):
            points.append((x,y));x+=C[j];y+=R[j]
        return tuple(points)

    @lru_cache(None)
    def chord(self,n,k):
        self.cosine(n)
        if type(k)is not int or not 0<=k<=n:raise ValueError('Chord separation outside polygon')
        k=min(k,n-k);C,_=self.trigonometric_rows(n)
        return self.q(k)+sum((2*(k-j)*C[j]for j in range(1,k)),self.K.zero)

    @lru_cache(None)
    def affine_weights(self,n,anchors):
        if (len(anchors)!=3 or len(set(anchors))!=3
            or any(type(i)is not int or not 0<=i<n for i in anchors)):
            raise ValueError('Three distinct regular polygon corner indices required')
        panel=self.polygon(n);a,b,c=(panel[i]for i in anchors)
        u=(b[0]-a[0],b[1]-a[1]);v=(c[0]-a[0],c[1]-a[1])
        determinant=u[0]*v[1]-u[1]*v[0]
        if not determinant:raise Unsupported('Zero exact regular-face affine determinant')
        rows=[]
        for p in panel:
            d=(p[0]-a[0],p[1]-a[1])
            wb=(d[0]*v[1]-d[1]*v[0])/determinant
            wc=(u[0]*d[1]-u[1]*d[0])/determinant
            rows.append((self.K.one-wb-wc,wb,wc))
        return tuple(rows)

    def weighted_seed(self,n,labels):
        if len(labels)!=n or len(set(labels))!=n:raise ValueError('Distinct complete base-face labels required')
        c=self.cosine(n)
        points={v:(x,y,self.K.zero)for v,(x,y)in zip(labels,self.polygon(n))}
        weights=(self.K.one,self.K.one-c*c,self.K.one)
        # This positive square root need not lie in K. It belongs only to the
        # later conversion from weighted coordinates to physical coordinates.
        scale=dict(schema='positive-base-sine-scale-v1',base_size=n,
            square_in_field=weights[1],positive=True,
            original_expression=S.sin(2*S.pi/n),included_in_coefficient_field=False)
        return points,weights,scale

    def arithmetic(self,expression,atoms):
        """Optional exact rational-operation AST evaluator with checked atoms.

        `atoms` must already map source-generated constants to their exact K
        elements. This is NOT an arbitrary algebraic expression converter.
        Unknown radicals/trig functions and zero inverses explicitly refuse.
        """
        expression=S.sympify(expression)
        @lru_cache(None)
        def visit(e):
            if e in atoms:return atoms[e]
            if e.is_Rational:return self.q(e)
            if e.is_Add:return sum((visit(a)for a in e.args),self.K.zero)
            if e.is_Mul:
                result=self.K.one
                for a in e.args:result*=visit(a)
                return result
            if e.is_Pow and e.exp.is_Integer:
                value=visit(e.base);power=int(e.exp)
                if power<0 and not value:raise Unsupported('Zero constant inverse')
                return value**power
            raise Unsupported('Coefficient expression is outside the source-generated rational-operation grammar')
        return visit(expression)

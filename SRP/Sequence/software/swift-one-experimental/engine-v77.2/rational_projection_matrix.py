"""Exact coefficient-field norm via a small polynomial multiplication matrix.

In Q[theta]/(M), multiplication by P(theta,t) has norm det(A) in the power
basis. A subset determinant uses only univariate polynomial sums/products;
there is no parameter division, polynomial gcd, or choice of a real embedding.
This primitive changes no pole or projective-infinity obligation.
"""
from time import monotonic
from flint import fmpq,fmpq_poly


def matrix_norm(polynomial,generator_count,field_modulus,max_field_degree=8,progress=lambda *a,**k:None):
    began=monotonic();terms={}
    for powers,c in polynomial.terms():
        if len(powers)!=generator_count+2 or any(powers[:generator_count]):raise ValueError('Uneliminated or mismatched quadratic generators')
        terms[(int(powers[-2]),int(powers[-1]))]=c
    if not terms:return fmpq_poly(0),dict(field_degree=0,parameter_degree=-1,seconds=monotonic()-began)
    degree=max(j for i,j in terms)
    if field_modulus is None:
        if any(i for i,j in terms):raise ValueError('Rational input retained a field generator')
        rows=[fmpq(0)]*(degree+1)
        for(i,j),c in terms.items():rows[j]=c
        return fmpq_poly(rows),dict(field_degree=1,parameter_degree=degree,seconds=monotonic()-began)
    descending=list(map(fmpq,field_modulus));d=len(descending)-1
    if d<1 or d>max_field_degree or not descending[0]:raise ValueError('Unsupported coefficient-field degree or modulus')
    # Normalize a nonmonic minimal polynomial by its constant leading unit.
    modulus=[c/descending[0]for c in reversed(descending)]
    highest=max(i for i,j in terms)+d-1;powers=[]
    for k in range(highest+1):
        if k<d:powers.append([fmpq(int(i==k))for i in range(d)])
        else:
            previous=powers[-1];lead=previous[-1]
            powers.append([(previous[i-1]if i else fmpq(0))-lead*modulus[i]for i in range(d)])
    coefficient_rows={i:[fmpq(0)]*(degree+1)for i,j in terms}
    for(i,j),c in terms.items():coefficient_rows[i][j]=c
    coefficients={i:fmpq_poly(row)for i,row in coefficient_rows.items()}
    matrix=[[fmpq_poly(0)for col in range(d)]for row in range(d)]
    for col in range(d):
        for exponent,p in coefficients.items():
            for row,c in enumerate(powers[exponent+col]):
                if c:matrix[row][col]+=p*c
    progress('multiplication_matrix',dimension=d,seconds=monotonic()-began)
    determinant={0:fmpq_poly(1)};products=0
    for mask in range(1<<d):
        if mask not in determinant:continue
        row=mask.bit_count()
        if row==d:continue
        for col in range(d):
            if mask&(1<<col):continue
            value=determinant[mask]*matrix[row][col];products+=1
            if (mask>>(col+1)).bit_count()%2:value=-value
            target=mask|(1<<col)
            determinant[target]=determinant.get(target,fmpq_poly(0))+value
    result=determinant[(1<<d)-1]
    progress('matrix_norm',dimension=d,degree=result.degree(),products=products,seconds=monotonic()-began)
    return result,dict(field_degree=d,input_parameter_degree=degree,parameter_degree=result.degree(),
                       subset_polynomial_products=products,division_free=True,seconds=monotonic()-began)


def coefficient_norm(polynomial,generator_count,field_modulus):
    return matrix_norm(polynomial,generator_count,field_modulus)[0]

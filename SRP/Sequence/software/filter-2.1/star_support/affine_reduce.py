"""Fraction-free elimination of unknown squared distances in face recurrences."""
from collections import Counter
from . import affine_field as K


def additional(faces,known,existing,n):
    unknown={}
    rows=[]
    vs=sorted({v for f in faces for v in f})
    def missing(pair):
        return unknown.setdefault(pair,n+len(unknown))
    for face in faces:
        if len(face)<4:
            continue
        s=K.add(K.ONE,K.twice_cos(len(face)))
        for j in range(len(face)-3):
            for v in vs:
                row={}
                for w,co in zip(face[j:j+4],(K.integer(-1),s,K.neg(s),K.ONE)):
                    pair=(w,v) if w<v else (v,w)
                    form=known.get(pair)
                    if form is None:
                        form=((missing(pair),K.ONE),)
                    for i,q in form:
                        row[i]=K.add(row.get(i,K.ZERO),K.mul(co,q))
                row={i:q for i,q in row.items() if q!=K.ZERO}
                if row:
                    rows.append(row)
    rows.extend(dict(form) for form in sorted(existing))
    counts=Counter(i for row in rows for i in row)
    order={v:i for i,v in enumerate(sorted(counts,key=lambda i:(i==-1,i<n,counts[i],i)))}
    basis={}
    result=set()
    def subtract_multiple(row,other,i):
        a,b=row[i],other[i]
        return {k:c for k in row.keys()|other.keys()
                if (c:=K.sub(K.mul(b,row.get(k,K.ZERO)),K.mul(a,other.get(k,K.ZERO))))!=K.ZERO}
    # Dropping a long or arithmetically unwieldy consequence only relaxes the solver.
    def affordable(row):
        return all(max(abs(x).bit_length() for x in q)<=160 for q in row.values())
    for row in sorted(rows,key=len):
        while row and len(row)<=18 and affordable(row):
            i=min(row,key=order.get)
            row=K.primitive(row,i)
            if i<n and len(row)<=8:
                result.add(tuple(sorted(row.items())))
            if i not in basis:
                basis[i]=row
                break
            row=subtract_multiple(row,basis[i],i)
    for i in sorted(order,key=order.get,reverse=True):
        if i not in basis:
            continue
        row=basis[i]
        for j in sorted(row.keys()-{i},key=order.get):
            if j not in basis or j not in row or len(row)>12 or not affordable(row):
                continue
            row=subtract_multiple(row,basis[j],j)
            if len(row)<=12 and i in row:
                row=K.primitive(row,i)
        if len(row)<=12 and affordable(row):
            basis[i]=row
        if row and all(k<n for k in row) and len(row)<=8:
            result.add(tuple(sorted(row.items())))
    return result

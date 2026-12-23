"""Data-only symbolic checkpoints. No pickle, eval, or executable expressions."""
from .tower import Element

def encode(T,K,points,construction,closures,tested,stage):
    def coefficient(c):return [str(x) for x in (c.to_list() if not K.is_QQ else [c])]
    def polynomial(p):return [[m[0],coefficient(c)] for m,c in sorted(p.items())]
    def fraction(q):return [polynomial(q.numer),polynomial(q.denom)]
    def element(e):return [[m,fraction(c)] for m,c in sorted(e.c.items())]
    return dict(stage=stage,relations=[element(r) for r in T.relations],
        poles=[polynomial(p) for p in T.poles.values()],
        points=[[v,[element(x) for x in p]] for v,p in points.items()],
        construction=construction,tested=[list(p) for p in sorted(tested)],
        closures=[dict(c,norm=fraction(c['norm'])) for c in closures])

def decode(data,T,K):
    def coefficient(cs):
        from sympy.polys.domains import QQ
        q=[QQ(x) for x in cs]
        return q[0] if K.is_QQ else K.dtype(q,K.mod.to_list(),K.dom)
    def polynomial(rows):return T.F.ring.from_dict({(m,):coefficient(c) for m,c in rows})
    def fraction(q):return T.F.new(polynomial(q[0]),polynomial(q[1]))
    def element(rows):return Element(T,{m:fraction(c) for m,c in rows})
    T.relations=[element(r) for r in data['relations']]
    T.poles={str(p):p for p in map(polynomial,data['poles'])}
    return ({v:tuple(map(element,p)) for v,p in data['points']},data['construction'],
            [dict(c,norm=fraction(c['norm'])) for c in data['closures']],
            set(map(tuple,data['tested'])),data['stage'])

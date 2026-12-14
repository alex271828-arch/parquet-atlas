"""Search for a geometric five-face PP outside an archive, using only the site count.

The variables are convex-hull vertices, supporting planes, and their unknown
facet cycles. All finite indices are forced to take values in a finite set of
real integers. The emitted problem is quantifier-free nonlinear real arithmetic.
Faces and their incidences are solved simultaneously. No host or map is input.

A face plane has equation normal.point=1, choosing the origin in the interior.
Every other active vertex is on its inner side. Consecutive sides turn strictly
left, and their prescribed interior angles give one positive turn. Every edge
is shared with another listed supporting face. Consequently the listed maximal
faces are closed under dual adjacency and exhaust the hull boundary.

Rooting the dual breadth-first search fixes face and vertex discovery order.
A blocker compares every cyclic row including its angles. Archive embeddings,
rectangle selections and coordinates play no role in blocking an angular type.
"""
import argparse
import hashlib
import json
from pathlib import Path
from fractions import Fraction
from math import isqrt
import subprocess
import sys
import tempfile
import time

from parquet_site_hull_catalogue import load_catalogue, rooted_words


def op(token, *values):
    return "(" + token + " " + " ".join(map(str, values)) + ")"


def either(items):
    terms = list(items)
    return op("or", *terms) if terms else "false"


def all_of(items):
    terms = list(items)
    return op("and", *terms) if terms else "true"


def add(items):
    terms = list(items)
    return op("+", *terms) if terms else "0"


def dot(a, b):
    return add(op("*", x, y) for x, y in zip(a, b))


def cross(a, b):
    return [op("-", op("*", a[j], b[k]), op("*", a[k], b[j]))
            for j, k in ((1,2), (2,0), (0,1))]


def lookup(items, index="index", start=0):
    if len(items) == 1:
        return items[0]
    mid = len(items)//2
    return op("ite", op("<", index, start+mid), lookup(items[:mid],index,start),
              lookup(items[mid:],index,start+mid))


def vector(prefix, i):
    return [f"{prefix}{axis}_{i}" for axis in "xyz"]


def count(conditions):
    return add(op("ite", c, 1, 0) for c in conditions)


def row_code(ring, angles):
    # In each fixed slot, 1 + 4*vertex + angle_index is positive and < 256.
    return sum((1 + 4*v + (60,90,108,120).index(a))*256**j
               for j, (v,a) in enumerate(zip(ring,angles)))


def control_values(control):
    import z3
    vals = {}
    word = control["word"]
    n = len(control["points"])
    vals.update(N=n, F=len(word))
    for i, point in control["points"].items():
        vals.update(zip(vector("v", i), point))
    for f,(kind,ring,angles) in enumerate(word):
        vals[f"k{f}"] = {"T":3,"R":4,"P":5,"A":6,"Z":6}[kind]
        vals[f"r{f}"] = False  # this fixture uses six pentagons and six singletons
        vals.update(zip(vector("n", f),control["normals"][f]))
        for j in range(5):
            d=5*f+j
            vals[f"i{d}"] = ring[j] if j<len(ring) else 0
            vals[f"a{d}"] = angles[j] if j<len(ring) else 0
            vals[f"b{d}"] = control["neighbors"][f][j] if j<len(ring) else 0
            vals[f"l{d}"] = control["lengths"][f][j] if j<len(ring) else 0
    def literal(x):
        if isinstance(x,bool):
            return str(x).lower()
        if isinstance(x,int):
            return str(x)
        x=z3.simplify(x)
        if z3.is_rational_value(x):
            return x.sexpr()
        # All geometry of this control lies in one quadratic field. Separate
        # root-obj literals would introduce many unnecessary algebraic roots.
        coeff=[int(str(q)) for q in x.poly()]
        if len(coeff)!=3:
            raise ArithmeticError("Expected a quadratic fixture coordinate")
        c,b,a=coeff
        center=Fraction(-b,2*a)
        square=Fraction(b*b-4*a*c,20*a*a)
        rad=Fraction(isqrt(square.numerator),isqrt(square.denominator))
        if rad*rad!=square:
            raise ArithmeticError("Fixture coefficient is outside Q(sqrt(5))")
        def rational(q):
            return z3.Q(q.numerator,q.denominator)
        if z3.is_true(z3.simplify(x<rational(center))):
            rad=-rad
        if not z3.is_true(z3.simplify(x==rational(center)+rational(rad)*z3.Sqrt(5))):
            raise ArithmeticError("Incorrect quadratic coefficient")
        return op("+",rational(center).sexpr(),op("*",rational(rad).sexpr(),"sqrt5"))
    def key(v):
        return v.sexpr() if isinstance(v,z3.ExprRef) else (type(v),v)
    distinct={key(v):v for v in vals.values()}
    literals={k:literal(v) for k,v in distinct.items()}
    return {k:literals[key(v)] for k,v in vals.items()}


class Formula:
    def __init__(self, pins):
        self.lines=["(set-logic QF_NRA)"]
        self.pins=pins

    def var(self, name, sort="Real"):
        if name in self.pins:
            self.define(name,self.pins[name],sort)
        else:
            self.lines.append(f"(declare-const {name} {sort})")
        return name

    def define(self,name,expr,sort="Real"):
        self.lines.append(f"(define-fun {name} () {sort} {expr})")
        return name

    def eqvar(self, name, expr, sort="Real"):
        # Give the solver a shared symbol instead of expanding a nested macro.
        if self.pins:
            return self.define(name,expr,sort)
        self.var(name,sort)
        self.require(op("=",name,expr))
        return name

    def require(self,expr):
        self.lines.append(f"(assert {expr})")

    def table(self,name,items):
        self.lines.append(f"(define-fun {name} ((index Real)) Real {lookup(items)})")

    def member(self,var,values):
        self.require(either(op("=",var,value) for value in values))


def make_formula(p, vertices, faces, catalogue, control=None):
    pins = control_values(control) if control else {}
    max_n = vertices or 24+3*p
    max_f = faces or 2*max_n-4-2*p
    if max_f < max(p,4):
        # Euler leaves too few faces for either a 3-polytope or p pentagons.
        return "(set-logic QF_NRA)\n(assert false)\n(check-sat)\n",0
    m=Formula(pins)
    N=m.var("N")
    F=m.var("F")
    m.member(N,[vertices] if vertices else range(4,max_n+1))
    m.member(F,[faces] if faces else range(max(4,p),max_f+1))
    # Every vertex of a three-dimensional convex hull has degree at least 3.
    # Together with Euler this inexpensive necessary inequality prunes orders
    # where the required faces cannot share enough edges.
    m.require("(>= (* 2 F) (+ N 4))")
    if vertices and 2*(2*vertices-4-2*p)==vertices+4:
        # Euler forces zero quadrilaterals and equality in 2E >= 3N.
        # At a trivalent edge the two angles adjoining the edge agree at
        # its two ends, since every facet is equiangular here. The spherical
        # cosine rule and common dihedral then fix the third angle equally
        # at both ends. Thus all vertices have the same number of pentagons.
        m.require(either(op("=",op("*",j,N),5*p) for j in range(4)))
    m.var("sqrt5")
    m.require("(and (> sqrt5 0) (= (* sqrt5 sqrt5) 5))")
    for v in range(max_n):
        for symbol in vector("v",v):
            m.var(symbol)
    for axis in "xyz":
        m.table("vertex"+axis,[f"v{axis}_{i}" for i in range(max_n)])
    for i in range(max_n):
        for j in range(i):
            m.require(op("=>",op("<",i,N),either(op("distinct",x,y) for x,y in
                        zip(vector("v",i),vector("v",j)))))

    for f in range(max_f):
        k=m.var(f"k{f}")
        m.var(f"r{f}","Bool")
        m.member(k,[0,3,4,5,6])
        m.require(op("=",op("<",f,F),op("distinct",k,0)))
        m.require(op("=>",f"r{f}",op("=",k,4)))
        m.define(f"size{f}",op("ite",op("=",k,6),4,k))
        for symbol in vector("n",f):
            m.var(symbol)
        for j in range(5):
            d=5*f+j
            m.define(f"on{d}",op("<",j,f"size{f}"),"Bool")
            for symbol in [f"i{d}",f"a{d}",f"b{d}",f"l{d}"]:
                m.var(symbol)
    if p:
        m.require("(= k0 5)")
    for j in range(5):
        m.require(op("=>",f"on{j}",op("=",f"i{j}",j)))
    m.require(op("=",count(op("=",f"k{f}",5) for f in range(max_f)),p))
    quads=count(either([op("=",f"k{f}",4),op("=",f"k{f}",6)]) for f in range(max_f))
    m.require(op("=",op("+",F,quads,4+2*p),op("*",2,N)))
    for off,name in [(0,"start"),(1,"second")]:
        m.table(name,[f"i{5*f+off}" for f in range(max_f)])
    for axis in "xyz":
        m.table("normal"+axis,[f"n{axis}_{i}" for i in range(max_f)])
    if not control:
        # Interior origin, outward root normal up, unit first side along +x.
        # A similarity achieves this for every admissible labelled hull.
        for axis in "xyz":
            m.require(op("=",0,add(op("ite",op("<",v,N),f"v{axis}_{v}",0)
                                   for v in range(max_n))))
        m.require("(and (= nx_0 0) (= ny_0 0) (> nz_0 0) (= vy_0 vy_1) (= (- vx_1 vx_0) 1))")

    for f in range(max_f):
        normal=vector("n",f)
        for h in range(f):
            m.require(op("=>",op("<",f,F),either(op("distinct",x,y)
                         for x,y in zip(normal,vector("n",h)))))
        for v in range(max_n):
            inc=m.eqvar(f"in{f}_{v}",either(all_of([f"on{5*f+j}",op("=",f"i{5*f+j}",v)])
                                for j in range(5)),"Bool")
            height=dot(normal,vector("v",v))
            m.require(op("=>",all_of([op("<",f,F),op("<",v,N)]),
                         op("ite",inc,op("=",height,1),op("<",height,1))))
    for v in range(max_n):
        incident=count(f"in{f}_{v}" for f in range(max_f))
        m.require(op("=>",op("<",v,N),all_of([op("<=",3,incident),op("<=",incident,5)])))
        m.define(f"covered{v}",either(all_of([f"in{f}_{v}",either([op("=",f"k{f}",5),f"r{f}"])])
                   for f in range(max_f)),"Bool")
    sites=add([p,count(f"r{f}" for f in range(max_f)),
               count(all_of([op("<",v,N),op("not",f"covered{v}")]) for v in range(max_n))])
    m.require(op("<=",sites,12))

    old_vertex="(- 1)"
    old_face="0"
    for f in range(max_f):
        size=f"size{f}"
        for j in range(5):
            d=5*f+j
            vid,angle,b,l=[f"{prefix}{d}" for prefix in ("i","a","b","l")]
            # Discovery order also proves integrality, with the finite-domain
            # test preventing fractional values between previously seen IDs.
            for symbol,bound,cap in [(vid,N,max_n),(b,F,max_f)]:
                m.member(symbol,range(cap))
                m.require(op("=>",f"on{d}",op("<",symbol,bound)))
            m.require(op("=>",op("not",f"on{d}"),all_of(op("=",s,0) for s in (vid,angle,b,l))))
            m.require(op("=>",f"on{d}",all_of([op("<=",vid,op("+",old_vertex,1)),
                  op("<=",b,op("+",old_face,1)),op("<=",f,old_face),
                  op("distinct",b,f),op(">",l,0)])))
            nxt=f"next{d}"
            next_slot=5*f+(j+1)%5
            m.define(nxt,op("ite",op("<",j+1,size),f"i{next_slot}",f"i{5*f}"))
            m.require(op("=>",all_of([f"on{d}",op(">",b,old_face)]),
                         all_of([op("=",op("start",b),nxt),op("=",op("second",b),vid)])))
            old_face=m.eqvar(f"df{d}",op("ite",op(">",b,old_face),b,old_face))
            old_vertex=m.eqvar(f"dv{d}",op("ite",op(">",vid,old_vertex),vid,old_vertex))
            coord=[m.eqvar(s,op("vertex"+axis,vid)) for s,axis in zip(vector("c",d),"xyz")]
            other=[op("normal"+axis,b) for axis in "xyz"]
            # Both endpoints belong to the supporting face across this side.
            end=[op("vertex"+axis,nxt) for axis in "xyz"]
            m.require(op("=>",f"on{d}",all_of([op("=",dot(other,coord),1),
                                               op("=",dot(other,end),1)])))
            edge=[m.eqvar(s,op("-",b1,a1)) for s,a1,b1 in zip(vector("e",d),coord,end)]
            m.require(op("=>",f"on{d}",op("=",op("*",l,l),dot(edge,edge))))
            k=f"k{f}"
            shape=op("ite",op("=",k,3),op("=",angle,60),
                        op("ite",op("=",k,5),op("=",angle,108),
                            op("ite",op("=",k,4),op("=",angle,90),
                               either([op("=",angle,60),op("=",angle,120)]))))
            m.require(op("=>",f"on{d}",shape))
            for t in range(j):
                m.require(op("=>",f"on{d}",op("distinct",vid,f"i{5*f+t}")))
        # A nonrectangular quad has exactly two acute angles.
        m.require(op("=>",op("=",f"k{f}",6),op("=",count(op("=",f"a{5*f+j}",60)
                                                        for j in range(4)),2)))
        for j in range(5):
            d=5*f+j
            for t,cond in [(5*f+(j+1)%5,op("<",j+1,size)),(5*f,op("=",j+1,size))]:
                ed,et=vector("e",d),vector("e",t)
                L=op("*",f"l{d}",f"l{t}")
                a=f"a{t}"
                # Four times the cosine of the exterior turn.
                coefficient=op("ite",op("=",a,60),"(- 2)",op("ite",op("=",a,120),2,
                            op("ite",op("=",a,108),op("-","sqrt5",1),0)))
                m.require(op("=>",all_of([f"on{d}",cond]),all_of([
                    op("=",op("*",4,dot(ed,et)),op("*",coefficient,L)),
                    op(">",dot(cross(ed,et),vector("n",f)),0)])))
        digits=[]
        for j in range(5):
            d=5*f+j
            ai=op("ite",op("=",f"a{d}",60),0,op("ite",op("=",f"a{d}",90),1,
                    op("ite",op("=",f"a{d}",108),2,3)))
            digits.append(op("ite",f"on{d}",op("*",256**j,op("+",1,op("*",4,f"i{d}"),ai)),0))
        m.eqvar(f"row{f}",add(digits))
    m.require(op("=",old_face,op("-",F,1)))
    m.require(op("=",old_vertex,op("-",N,1)))

    groups={}
    root_total=0
    for uid,fs in catalogue.items():
        n=len({v for ring,_ in fs for v in ring})
        if (vertices and vertices!=n) or (faces and faces!=len(fs)):
            continue
        words=rooted_words(fs,p)
        root_total += len(words)
        for word in sorted(words):
            group=groups.setdefault((n,len(fs)),[])
            group.append(tuple(row_code(ring,angles) for _,ring,angles in word))
    for (n,nfaces),words in groups.items():
        match=either(all_of(op("=",f"row{f}",code) for f,code in enumerate(word)) for word in words)
        m.require(op("=>",all_of([op("=",N,n),op("=",F,nfaces)]),op("not",match)))
    return "\n".join(m.lines)+"\n(check-sat)\n",root_total


def solve_file(path, limit_ms, memory_mb, p, engine):
    import z3
    from parquet_decode_host import project_code, fingerprint
    from parquet_host_geometry import _verify_points
    solver=z3.Tactic("smt").solver() if engine=="smt" else z3.SolverFor("QF_NRA")
    solver.set(timeout=limit_ms,max_memory=memory_mb)
    solver.from_file(str(path))
    t0=time.monotonic()
    status=solver.check()
    out={"status":str(status),"solve_seconds":round(time.monotonic()-t0,3)}
    if status==z3.unknown:
        out["reason"]=solver.reason_unknown()
    if status==z3.sat:
        model=solver.model()
        # Controls use definitions rather than declarations; independent
        # extraction from those values is done in the control fixture.
        if "(declare-const N Real)" not in path.read_text():
            return out
        def value(sym):
            return model.eval(z3.Real(sym),model_completion=True)
        def integer(sym):
            x=value(sym)
            if not z3.is_rational_value(x) or x.denominator_as_long()!=1:
                raise ValueError("A finite index was not integral")
            return x.numerator_as_long()
        points={i:tuple(value(s) for s in vector("v",i)) for i in range(integer("N"))}
        facets=[]
        for f in range(integer("F")):
            k=integer(f"k{f}")
            ds=range(5*f,5*f+(4 if k==6 else k))
            facets.append(([integer(f"i{d}") for d in ds],[integer(f"a{d}") for d in ds]))
        if sum(len(r)==5 for r,_ in facets)!=p or not _verify_points(facets,points):
            raise ArithmeticError("Returned witness failed strict facet verification")
        out.update(id=fingerprint(project_code(facets)),facets=facets,
                   coordinates={i:[x.sexpr() for x in point] for i,point in points.items()})
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pentagons",type=int,default=6,choices=range(13))
    parser.add_argument("--vertices",type=int)
    parser.add_argument("--faces",type=int)
    parser.add_argument("--seconds",type=int,default=30)
    parser.add_argument("--memory-mb",type=int,default=1536)
    parser.add_argument("--engine",choices=("smt","nlsat"),default="nlsat",
                        help="Z3 strategy for the same quantifier-free real formula")
    parser.add_argument("--control",action="store_true",help="pin every site coordinate and hull row of a known p=6 example")
    parser.add_argument("--withhold",help="omit one catalogue ID")
    parser.add_argument("--save-smt",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--worker",type=Path,help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.worker:
        print(json.dumps(solve_file(args.worker,1000*args.seconds,args.memory_mb,args.pentagons,args.engine)))
        return
    if args.seconds<1 or args.memory_mb<128:
        parser.error("Time and memory limits must be positive and at least 128 MiB of memory is needed")
    if args.vertices is not None and not 4<=args.vertices<=24+3*args.pentagons:
        parser.error("Vertex count outside curvature bounds")
    catalogue=load_catalogue(args.pentagons)
    if args.withhold:
        if args.withhold not in catalogue:
            parser.error("Withheld type is absent from this pentagon class")
        del catalogue[args.withhold]
    control=None
    if args.control:
        from parquet_site_hull_fixtures import rooted_control
        if args.pentagons!=6:
            parser.error("The control has six pentagons")
        control=rooted_control()
        if args.vertices not in (None,len(control["points"])) or args.faces not in (None,len(control["word"])):
            parser.error("Vertex/face restriction does not fit the control")
        args.vertices=len(control["points"])
        args.faces=len(control["word"])
    if args.faces is not None and not max(4,args.pentagons)<=args.faces<=2*(args.vertices or 24+3*args.pentagons)-4-2*args.pentagons:
        parser.error("Face count outside Euler bounds")
    started=time.monotonic()
    formula,roots=make_formula(args.pentagons,args.vertices,args.faces,catalogue,control)
    generation=round(time.monotonic()-started,3)
    import z3
    out=dict(p=args.pentagons,vertices=args.vertices,faces=args.faces,control=bool(control),
             engine=args.engine,z3_version=z3.get_version_string(),
             withheld=args.withhold,catalogue_types=len(catalogue),blocked_rooted_words=roots,
             formula_bytes=len(formula),formula_sha256=hashlib.sha256(formula.encode()).hexdigest(),
             generation_seconds=generation,solver_seconds_limit=args.seconds,solver_memory_mb=args.memory_mb)
    with tempfile.TemporaryDirectory() as directory:
        path=args.save_smt or Path(directory)/"decision.smt2"
        path.write_text(formula)
        cmd=[sys.executable,__file__,"--worker",str(path),"--seconds",str(args.seconds),
             "--memory-mb",str(args.memory_mb),"--pentagons",str(args.pentagons),"--engine",args.engine]
        t=time.monotonic()
        try:
            child=subprocess.run(cmd,capture_output=True,text=True,timeout=args.seconds+30)
            if child.returncode==0:
                out.update(json.loads(child.stdout))
            else:
                out.update(status="error",message=(child.stderr or child.stdout)[-1300:],returncode=child.returncode)
        except subprocess.TimeoutExpired:
            out.update(status="unknown",reason="worker wall-time limit including parsing")
        out["worker_wall_seconds"]=round(time.monotonic()-t,3)
    if "id" in out and out["id"] in catalogue:
        raise ArithmeticError("Excluded catalogue type returned by solver")
    if args.output:
        args.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("facets","coordinates")},indent=2))


if __name__=="__main__":
    main()

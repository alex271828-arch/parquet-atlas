"""Necessary intrinsic test on a contracted ordinary map. No fold guesses.

Use integer certificates on T, A, Z, B, H, R and P. Every old edge is
strictly positive. At a 3535 site use a nonnegative common cutting length.
Overestimate admissibility by allowing the split even without the required
fold. Require the exact number of cuts on one potential B.
"""
from pathlib import Path
import sys
GROWTH = Path(__file__).resolve().parents[1]/'z_universal/strict/growth'
sys.path.insert(0, str(GROWTH/'sources'))
from fastphase import phase

def marks(t):
    """Each pair gives the compulsory open and closed sites on a single B."""
    choices=set()
    for f in t.faces:
        if any(t.label[d] not in (3,6) for d in f):
            continue
        acute=frozenset(t.vid[d] for d in f if t.label[d]==3)
        for v in acute:
            opened=acute-{v}
            if opened.issubset(t.optional):
                choices.add((tuple(sorted(opened)), (v,) if v in t.optional else ()))
    return sorted(choices,key=lambda a:(len(a[0])+len(a[1]),a))

def matrix(t):
    """One integer column per coefficient per shared length, old or optional.

    Unknowns are in Q(tau), tau^2=1-tau. A triangular-grid row corrects
    BOTH sides of a clipped corner by the same variable. Omit equations
    on faces above 6, a relaxation only. With no P use rationals.
    """
    old={d:i for i,d in enumerate(d for d,g in enumerate(t.twin) if d<g)}
    slots={v:j+len(old) for j,v in enumerate(t.optional)}
    rows=[]
    for f in t.faces:
        word=tuple(t.label[d] for d in f)
        if word[0]>6:
            continue
        if word[0] in (4,5):
            terms=phase.lengths._coefficients(word)
        else:
            u,v=1,0
            xy=[]
            for d in f:
                xy.append(((u,0),(v,0)))
                for _ in range(6//t.label[t.follow[d]]):
                    u,v=-v,u+v
            assert (u,v)==(1,0)
            terms=zip(*xy)
        for coeff in terms:
            row=[]
            for d,(a,b) in zip(f,coeff):
                if a==b==0: continue
                row.append((old[min(d,t.twin[d])],a,b))
                for end in (d,t.follow[d]):
                    if t.label[end]==3 and t.vid[end] in slots:
                        row.append((slots[t.vid[end]],a,b))
            rows.append(row)
    dim=2 if t.pentagons else 1
    cols=[[[0]*(len(rows)*dim) for _ in range(dim)] for _ in range(len(old)+len(slots))]
    for i,row in enumerate(rows):
        for j,a,b in row:
            cols[j][0][dim*i]+=a
            if dim==2:
                cols[j][0][2*i+1]+=b
                cols[j][1][2*i]+=b
                cols[j][1][2*i+1]+=a-b
    return cols,slots

def feasible(cols,required,forbidden):
    """Search the maximal nonnegative support by exact primal/dual steps."""
    active=set(range(len(cols)))-forbidden
    while required<=active:
        ids=[(i,c) for i in sorted(active) for c in cols[i]]
        live,proof=phase.lengths._phase_one([c for i,c in ids])
        if not phase.lengths._verified([c for i,c in ids],live,proof):
            raise ArithmeticError("invalid certificate")
        if live: return True
        killed={i for i,c in ids if sum(a*b for a,b in zip(c,proof))>0}
        if not killed: raise ArithmeticError("no certified zero")
        active-=killed
    return False

def verdict(t,choices):
    cols,slots=matrix(t)
    old=set(range(len(cols)-len(slots)))
    if not feasible(cols,old,set()): return "no positive lengths"
    for plus,zero in choices:
        if not plus and not zero: return "kept"
        if feasible(cols,old|{slots[i] for i in plus},{slots[i] for i in zero}):
            return "kept"
    return "no metric B"


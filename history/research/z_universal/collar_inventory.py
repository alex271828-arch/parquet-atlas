"""Count mixed-star inventories, including vertices incident to zero or several pentagons."""
from collections import Counter,defaultdict
from time import monotonic

def role(w):return min(w,w[0]+w[:0:-1])
def vertex_type(w):
    return min(t[i:]+t[:i] for t in (w,w[::-1]) for i in range(len(w)))
def face_type(w):
    n=len(w)
    if n==3:return 'T'
    if n==5:return 'P'
    if w[0][0]=='4':return 'R'
    return 'A' if w[0][0]==w[2][0] else 'Z'

def add_grouped_edges(model, rows, counts, darts):
    """Opposite sides of a physical edge have matching stars and a common fold.

    Put overlapping fold masks of one unoriented edge type in the same
    connected component.  Within a component, the two side counts must match;
    a type which is its own opposite must occur an even number of times.
    """
    from eight_collars_balance import canonical_edge, left, right
    by_type=defaultdict(list)
    for i,row in enumerate(rows):
        words=row['fans']
        for j,b in enumerate(words):
            a=words[j-1]
            side=canonical_edge(a,b)
            opposite=canonical_edge(right(b),left(a))
            edge=tuple(sorted((side,opposite)))
            by_type[edge].append((side==edge[0],row['edge_cells'][j],i))
    for (side,opposite),slots in by_type.items():
        components=[]
        for mask in {mask for _,mask,_ in slots}:
            disjoint=[]
            for other in components:
                if other&mask:mask|=other
                else:disjoint.append(other)
            components=disjoint+[mask]
        for component in components:
            coeff=Counter()
            for positive,mask,i in slots:
                if mask&component:coeff[i]+=1 if positive else -1
            value=sum(c*counts[i] for i,c in coeff.items() if c)
            if side==opposite:
                # At most half of all darts can be edges in this component.
                half=model.new_int_var(0,darts//2,'pairs')
                model.add(value==2*half)
            else:model.add(value==0)

def inventories(rows,pairs,inventory,vertices,seconds=30,visit=None):
    from ortools.sat.python import cp_model
    end=monotonic()+seconds
    m=cp_model.CpModel()
    byface=defaultdict(list);incidence=defaultdict(list);use=defaultdict(list)
    counts=[];types=set()
    for i,row in enumerate(rows):
        words=row['fans'];kind=face_type(words)
        c=m.new_int_var(0,inventory[kind],f'f{i}');counts.append(c);byface[kind].append(c)
        for w in words:
            types.add(vertex_type(w));incidence[role(w)].append(c)
    for k,n in inventory.items():m.add(sum(byface[k])==n)
    used=defaultdict(list);ns=[]
    for i,w in enumerate(sorted(types)):
        n=m.new_int_var(0,vertices,f'v{i}');ns.append(n)
        for j in range(len(w)):used[role(w[j:]+w[:j])].append(n)
    m.add(sum(ns)==vertices)
    for w in set(incidence)|set(used):
        m.add(sum(incidence[w])==sum(used[w]))
    if pairs is None:
        darts=2*(vertices+sum(inventory.values())-2)
        add_grouped_edges(m,rows,counts,darts)
    else:
        for i,j,k,l in pairs:
            y=m.new_int_var(0,min(inventory[face_type(rows[i]['fans'])],inventory[face_type(rows[k]['fans'])]),f'e{i}_{j}_{k}_{l}')
            use[i,j].append(y);use[k,l].append(y)
        for i,r in enumerate(rows):
            for j in range(len(r['fans'])):m.add(sum(use[i,j])==counts[i])
    s=cp_model.CpSolver();s.parameters.num_search_workers=1
    result=[];status=None
    while monotonic()<end:
        s.parameters.max_time_in_seconds=max(1e-4,end-monotonic())
        status=s.solve(m)
        if status==cp_model.INFEASIBLE:return dict(exhausted=True,solutions=result)
        if status not in (cp_model.FEASIBLE,cp_model.OPTIMAL):break
        mult=[s.value(c) for c in counts]
        selected=[(i,a) for i,a in enumerate(mult) if a]
        m.add_forbidden_assignments(counts,[mult])
        if visit is None:result.append(selected)
        else:visit(selected)
    return dict(exhausted=False,solutions=result,last_solver_status=s.status_name(status) if status is not None else 'time limit before solve')

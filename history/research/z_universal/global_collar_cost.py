"""Count the number of completed DFS paths before budget, necklace and closure tests.

Groups that share the same face alphabet and eligible single stars have the
same endpoint transition graph for constructing a collar. Transfer its path
counts, without listing any of the paths.
"""
from collections import Counter
import json
from time import monotonic
from collars import CollarTable, WORDS
from global_collar_menu import transitions
from face_budgets import inventories


def menu_class(budget):
    t,r,a,z,p=budget
    # Only tests in CollarTable forming 'stars' and 'pairs' affect this key.
    # No star has >5 equal corners. Charge per star is <=6.
    return (tuple(k for k,n in zip('TRAZP',budget) if n),
            min(3,p),min(6,24-2*p),min(5,3*t+2*(a+z)),
            min(5,4*r),min(5,2*(a+z)))


def count(table):
    totals=Counter()
    same,edges=transitions(table.inventory,table.stars)
    for k in table.inventory:
        face=WORDS[k]
        face=min(face[i:]+face[:i] for i in range(len(face)))
        # For each fixed starting star also check the last-to-first edge.
        leaves=closed=0
        for start in same[face[0]]:
            states={start:1}
            for a in face[1:]:
                new=Counter()
                for s,m in states.items():
                    for e in edges[s,a]:new[e]+=m
                states=new
            leaves+=sum(states.values())
            closed+=sum(m for s,m in states.items() if start in edges[s,face[0]])
        totals['leaves']+=leaves;totals['cyclic']+=closed
    return totals


def main():
    start=monotonic();classes={};multiplicity=Counter()
    for v,b in inventories():
        if b[3]!=2:continue
        k=menu_class(b)
        multiplicity[k]+=1
        if k not in classes:classes[k]=dict(zip('TRAZP',b))
    details=[]
    shared={}
    for k,inv in classes.items():
        table=CollarTable(inv)
        signature=(tuple(table.inventory),table.stars)
        if signature not in shared:shared[signature]=count(table)
        totals=shared[signature]
        details.append(dict(palette=''.join(k[0]),representative=inv,
                            groups=multiplicity[k],oriented_paths=totals['leaves'],
                            cyclic_paths=totals['cyclic']))
    output=dict(groups=sum(multiplicity.values()),menu_classes=len(details),
                distinct_edge_transition_tables=len(shared),
                oriented_paths_across_groups=sum(x['oriented_paths']*x['groups'] for x in details),
                cyclic_paths_across_groups=sum(x['cyclic_paths']*x['groups'] for x in details),
                oriented_paths_if_shared=sum(x['leaves'] for x in shared.values()),
                cyclic_paths_if_shared=sum(x['cyclic'] for x in shared.values()),
                groups_by_minimum_number_of_paths={str(n):sum(x['groups'] for x in details if x['oriented_paths']>=n)
                                                    for n in (10000,100000,1000000,10000000,100000000)},
                classes=details,seconds=round(monotonic()-start,3))
    print(json.dumps(output,indent=2))


if __name__=='__main__':main()

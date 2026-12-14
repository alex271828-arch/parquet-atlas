"""Replay two length-obstruction chains on the two-Z snub family.

The chains use only opposite sides of an unconditioned triangle-pair site,
the equal legs of Z, and equilateral triangles at the indicated split sites.
No assignments to the other sites need to be generated.
"""
from contextlib import redirect_stdout
from io import StringIO

from parquet_az345_audit_snub import references, verify


LONG_TO_LEG = [(12,56),(48,52),(16,28),(4,5),(17,29),(49,53),(21,53),
               (8,32),(40,44),(24,36),(0,14),(2,12),(26,56)]
LONG_TO_SHORT = [(12,56),(52,56),(20,33),(9,20),(10,23),(34,46),(38,46),(2,26)]


def quadrilateral(faces, pair, switched_vertices):
    one,two = (faces[i] for i in pair)
    seam = set(one) & set(two)
    assert len(seam) == 2
    a,b = sorted(seam)
    x, = set(one) - seam
    y, = set(two) - seam
    cycle = (a,x,b,y)
    corners = [120 if (v in seam) != (v in switched_vertices) else 60 for v in cycle]
    edges = [tuple(sorted((v,w))) for v,w in zip(cycle,cycle[1:]+cycle[:1])]
    return edges,corners


def check():
    faces=next(fs for _,name,fs,_ in references() if name=='Snub Dodecahedron (laevo)')
    with redirect_stdout(StringIO()):
        matching,(first,second,switch,stabilizer)=verify()
    assert stabilizer==1
    always={}
    split_only={}
    trapezoids={}
    for pair in matching:
        switched=pair in (first,second)
        edges,corners=quadrilateral(faces,pair,set(switch) if switched else set())
        if switched:
            j, = [i for i in range(4) if corners[i]==corners[(i+1)%4]==60]
            legs=[edges[(j+1)%4],edges[(j+3)%4]]
            trapezoids[pair]=(edges[j],edges[(j+2)%4],legs)
            always[frozenset(legs)]=pair
        else:
            for i in range(2):
                always[frozenset((edges[i],edges[i+2]))]=pair
            for i in range(4):
                split_only[frozenset((edges[i],edges[(i+1)%4]))]=pair
    long_side,short_side,legs=trapezoids[second]
    assert LONG_TO_LEG[0]==LONG_TO_SHORT[0]==long_side
    assert LONG_TO_LEG[-1] in legs and LONG_TO_SHORT[-1]==short_side
    reports=[]
    for chain in (LONG_TO_LEG,LONG_TO_SHORT):
        patch=set()
        conditions=set()
        for a,b in zip(chain,chain[1:]):
            step=frozenset((a,b))
            if step in always:
                patch.add(always[step])
            else:
                pair=split_only[step]
                conditions.add(pair)
                patch.add(pair)
        patch.add(second)
        reports.append((len(patch),sorted(conditions),2**(len(matching)-2-len(conditions))))
    assert reports[0]==(12,[(33,89)],2**37)
    assert reports[1][0]==8 and len(reports[1][1])==3
    return reports


if __name__=='__main__':
    for sites,conditions,maps in check():
        print(f'{sites} sites; keeping {conditions} split excludes {maps:,} maps')

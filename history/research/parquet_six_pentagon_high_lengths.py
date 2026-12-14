"""Exact equal-edge propagation and strict trapezoid base obstructions.

All inputs consist of pairs (cyclic vertex tuple, interior angles in degrees).
Two equiangular pentagons with three corresponding lengths equal have all
five equal: the difference of their planar edge-closure equations has at
most two nonzero coefficients, and two pentagonal side directions are
linearly independent. All five rotations and both reflections are allowed.
The same statement applies to a pentagon compared with its own reordering.
"""
import argparse
from itertools import combinations_with_replacement
from pathlib import Path
from parquet_decode_host import polygon_kind


def edge(a,b):
    return (a,b) if a<b else (b,a)


def pentagonal_length_obstruction(facets):
    """Return a checkable trace for a zero length, or None when inconclusive."""
    parent={}
    def representative(e):
        parent.setdefault(e,e)
        while parent[e]!=e:
            e=parent[e]
        return e
    def merge(e,f):
        a,b=sorted((representative(e),representative(f)))
        if a==b:return False
        parent[b]=a
        return True

    pentagons=[]
    trapezoids=[]
    for i,(vs,w) in enumerate(facets):
        kind=polygon_kind(w)
        sides=tuple(edge(v,vs[(j+1)%len(vs)]) for j,v in enumerate(vs))
        if kind=='T':
            merge(sides[0],sides[1]);merge(sides[1],sides[2])
        elif kind in ('A','R'):
            merge(sides[0],sides[2]);merge(sides[1],sides[3])
        elif kind=='Z':
            short=next(j for j in range(4) if w[j]==w[(j+1)%4]==120)
            merge(sides[(short-1)%4],sides[(short+1)%4])
            trapezoids.append((i,sides[(short+2)%4],sides[short],sides[(short+1)%4]))
        else:
            pentagons.append((i,sides))
    alignments=[]
    for (i,a),(j,b) in combinations_with_replacement(pentagons,2):
        for rev in (False,True):
            row=b[::-1] if rev else b
            for start in range(5):
                alignments.append((i,j,rev,start,a,row[start:]+row[:start]))
    trace=[]
    while True:
        for f,long,short,leg in trapezoids:
            if representative(long)==representative(short):
                return dict(pentagonal_alignments=trace,trapezoid=f,zero_edge=leg)
            if representative(long)==representative(leg):
                return dict(pentagonal_alignments=trace,trapezoid=f,zero_edge=short)
        previous=len(trace)
        for i,j,rev,start,a,b in alignments:
            diff=[k for k in range(5) if representative(a[k])!=representative(b[k])]
            if not 1<=len(diff)<=2:continue
            for k in diff:merge(a[k],b[k])
            trace.append(dict(first=i,second=j,reverse=rev,start=start,positions=diff))
        if len(trace)==previous:return None


def load_maps(path):
    from parquet_small_z_shared_stars import WORDS_SORT
    deg={3:60,4:90,5:108,6:120}
    for line in path.read_text().splitlines():
        fs=[]
        for token in line.split():
            q,*vertices=map(int,token.split(','))
            fs.append((tuple(vertices),tuple(deg[a] for a in WORDS_SORT[q])))
        yield fs


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('maps',type=Path,nargs='*')
    ap.add_argument('--archive-control',action='store_true')
    ap.add_argument('--face-length-duals',action='store_true')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    from parquet_decode_host import fingerprint,project_code,intrinsic_lengths,check_length_exclusion
    import json
    report={'input_maps':[]}
    if args.archive_control:
        from parquet_site_hull_catalogue import load_catalogue
        catalogue=load_catalogue(6)
        for uid,fs in catalogue.items():
            if pentagonal_length_obstruction(fs) is not None:
                raise ValueError(f'archive control {uid} was excluded')
        report['realized_archive_controls']=len(catalogue)
    for path in args.maps:
        for i,fs in enumerate(load_maps(path),1):
            row=dict(source=path.name,line=i,unrooted_type=fingerprint(project_code(fs)),
                     equality_obstruction=pentagonal_length_obstruction(fs))
            if args.face_length_duals:
                lengths,obstruction=intrinsic_lengths(fs)
                if lengths is None:
                    if not check_length_exclusion(fs,obstruction['dual']):
                        raise ValueError('invalid separating dual vector')
                    row['dual']=obstruction['dual']
            report['input_maps'].append(row)
    if args.output:args.output.write_text(json.dumps(report,indent=2)+'\n')
    print('maps',len(report['input_maps']),'excluded by edge equalities',
          sum(x['equality_obstruction'] is not None for x in report['input_maps']),
          'archive controls',report.get('realized_archive_controls'))

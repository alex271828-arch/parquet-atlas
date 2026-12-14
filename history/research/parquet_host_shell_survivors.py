"""Resolve a complete candidate stream from parquet_host_shell_screen.py.

At every original vertex with enough adjacent trivalent vertices, solve its
spherical link from those prescribed dihedrals. Both endpoint answers for each
edge must coincide, including on edges joining two higher-valent vertices.
Only candidates passing these necessary exact checks need full geometry.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import islice
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from parquet_decode_host import check_decoration, emit, fingerprint, parse_host, polygon_kind, project_code, resolve
from parquet_host_folds import _Impossible, _star_folds
from parquet_host_vertex_shell import trivalent_fold
from parquet_icosa_archive import PlacementFinder


def groups(stream):
    rings, marks = [], []
    for line in stream:
        values = iter(map(int,line.split()[1:]))
        if line.startswith('G '):
            if rings:
                yield rings, marks
            rings, marks = [], []
            for n in values:
                ring=tuple(islice(values,n))
                if len(ring)!=n or n not in (3,4,5):
                    raise ValueError("bad ring")
                rings.append(ring)
        elif line.startswith('M'):
            marks.append(tuple(values))
        else:
            raise ValueError("bad candidate stream")
    if rings:
        yield rings, marks


def facets_for(rings, word):
    masks=iter(word)
    facets=[]
    for ring in rings:
        if len(ring)==4:
            mask=next(masks)
            if mask not in (0,3,5,6,9,10,12):
                raise ValueError("bad angle mask")
            angles=tuple((120 if mask & (1<<j) else 60) if mask else 90 for j in range(4))
        else:
            angles=((60 if len(ring)==3 else 108),)*len(ring)
        facets.append((ring,angles))
    if next(masks,None) is not None:
        raise ValueError("too many angle masks")
    return facets


def vertex_stars(faces):
    stars=[{} for _ in range(1+max(max(ring) for ring in faces))]
    for i,ring in enumerate(faces):
        for j,v in enumerate(ring):
            stars[v][ring[j-1]]=ring[(j+1)%len(ring)],(i,j)
    result=[]
    for ordered in stars:
        w=min(ordered)
        neighbors, sides=[], []
        for _ in ordered:
            neighbors.append(w)
            w, s=ordered[w]
            sides.append(s)
        if len(neighbors)!=len(set(neighbors)) or w!=neighbors[0]:
            raise ValueError("bad rotation system")
        result.append((neighbors,sides))
    return result


@lru_cache(maxsize=40000)
def fixed_link(angles, seeds):
    """Return all forced folds of a strictly convex link, or False if impossible."""
    n=len(angles)
    if len(seeds)<n-3:
        return ()
    known={j:trivalent_fold(*triple) for j,triple in seeds}
    try:
        result=dict(_star_folds(list(range(n)),list(angles),known))
    except _Impossible:
        return False
    if any(result[j]!=value for j,value in known.items()):
        return False
    return tuple(result[j] for j in range(n))


def compatible(stars,facets):
    prescribed={}
    def edge(v,w):
        return (v,w) if v<w else (w,v)
    words=[tuple(facets[i][1][j] for i,j in sides) for _,sides in stars]
    for v,(nbr,_) in enumerate(stars):
        if len(nbr)==3:
            angles=words[v]
            for j,w in enumerate(nbr):
                a,b=sorted((angles[j-1],angles[j]))
                triple=(a,b,angles[(j+1)%3])
                e=edge(v,w)
                if e in prescribed and trivalent_fold(*triple)!=trivalent_fold(*prescribed[e]):
                    return False
                prescribed[e]=triple
    solved={e:trivalent_fold(*triple) for e,triple in prescribed.items()}
    for v,(nbr,_) in enumerate(stars):
        if len(nbr)==3:
            continue
        seeds=tuple((j,prescribed[e]) for j,w in enumerate(nbr) if (e:=edge(v,w)) in prescribed)
        folds=fixed_link(words[v],seeds)
        if folds is False:
            return False
        for w,fold in zip(nbr,folds):
            e=edge(v,w)
            if e in solved and solved[e]!=fold:
                return False
            solved[e]=fold
    return True


def process(arg):
    rings,marks,full,timeout=arg
    stars=vertex_stars(rings)
    counts=Counter(labelled=len(marks))
    rows=[]
    seen=set()
    for word in marks:
        facets=facets_for(rings,word)
        if not compatible(stars,facets):
            counts['incompatible_links']+=1
            continue
        code=project_code(facets)
        if code in seen:
            continue
        seen.add(code)
        uid=fingerprint(code)
        if full:
            geometry=resolve(facets,timeout)
            counts[geometry['status']]+=1
            if geometry['status']=='excluded':
                continue
        else:
            geometry=dict(status='pending',method='angular screen')
            counts['pending']+=1
        rows.append(dict(id=uid,facets=facets,geometry=geometry))
    return counts,rows


def run(args):
    screen=json.loads(args.screen.read_text())
    host=parse_host(screen['host_graph6'])
    n=screen['vertices']
    totals=Counter()
    seen=set()
    with args.candidates.open() as source, PlacementFinder(host) as finder, NamedTemporaryFile(
            mode='w',dir=args.output.parent,prefix=args.output.name+'.',suffix='.partial',delete=False) as out:
        partial=Path(out.name)
        emit(out,dict(row='scope',format='shell-survivors-1',vertices=n,screen=screen,
                      full_geometry=args.geometry,geometry_timeout_ms=args.geometry_timeout_ms))
        tasks=((rings,words,args.geometry,args.geometry_timeout_ms) for rings,words in groups(source))
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for counts,rows in pool.map(process,tasks,chunksize=4):
                totals.update(counts)
                for record in rows:
                    if record['id'] in seen:
                        raise ValueError("map appears in two graph blocks")
                    seen.add(record['id'])
                    witness=finder.decoration(record['facets'])
                    if witness is None:
                        raise ValueError("missing host placement")
                    check_decoration(host,witness)
                    kinds=Counter(polygon_kind(angles) for _,angles in record['facets'])
                    emit(out,dict(row='map',vertices=n,face_counts=kinds,**witness,id=record['id'],geometry=record['geometry']))
        if totals['labelled']!=screen['counts']['retained_labelled_markings']:
            raise ValueError("candidate stream and native count differ")
        summary=dict(row='summary',counts=totals,enumeration_exhausted=True,
                     classification_complete=args.geometry and totals['pending']==0)
        emit(out,summary)
    partial.replace(args.output)
    print(json.dumps(summary))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('screen',type=Path)
    p.add_argument('candidates',type=Path)
    p.add_argument('-o','--output',type=Path,required=True)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--geometry',action='store_true')
    p.add_argument('--geometry-timeout-ms',type=int)
    run(p.parse_args())

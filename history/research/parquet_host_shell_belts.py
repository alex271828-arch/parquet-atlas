"""Intersect a screened shell's rooted-Z frontier with exact folds and pentagon belts.

Registered closed-root exceptions and the no-Z sector are handled separately
by parquet_host_frontier. This audit classifies the survivors of the open-Z
test, recording which gates were applied to each unrooted angular type.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
from zipfile import ZipFile
import gzip

from parquet_decode_host import LABEL, check_length_exclusion, fingerprint, intrinsic_lengths, project_code
from parquet_host_folds import resolve_folds
from parquet_host_frontier import dependencies, degree_test, supported, Z_MASKS
from parquet_host_shell_survivors import compatible, facets_for, groups, vertex_stars
from parquet_icosa_archive import ARCHIVE
from parquet_small_z_pentagon_frontier import partial_pentagons, orientations

OUT=Path(__file__).resolve().parents[1]/'output'


@lru_cache(maxsize=1)
def reference():
    rows=json.loads((OUT/'parquet-pass-5.json').read_text())['belts']
    lookup={}
    for name,row in rows.items():
        for orientation in orientations(row['fans']):
            if orientation in lookup and lookup[orientation]!=name:
                raise ValueError('identical belt assigned two names')
            lookup[orientation]=name
    known=set()
    with ZipFile(ARCHIVE) as z:
        for source in ('pentagons','pfree'):
            with gzip.GzipFile(fileobj=z.open(f'ports/{source}.jsonl.gz')) as file:
                known.update(row['id'] for row in map(json.loads,file))
    return lookup,rows,known


def screen_shard(path):
    allowed,_,_=dependencies()
    lookup,belts,known=reference()
    counts=Counter()
    records={}
    with path.open() as stream:
        for rings,words in groups(stream):
            bad=[j for j,deg in degree_test(rings) if deg not in ([4,4,4,4],[4,4,5,5])]
            stars=None
            for word in words:
                counts['stream']+=1
                if not any(w in Z_MASKS for w in word):
                    counts['without_Z']+=1
                    continue
                if any(word[j] in Z_MASKS for j in bad):
                    counts['outside_root_degree']+=1
                    continue
                facets=facets_for(rings,word)
                coded=[(r,tuple(LABEL[a] for a in w)) for r,w in facets]
                if not supported(coded,allowed):
                    counts['outside_root_layer']+=1
                    continue
                counts['all_Z_layers_in_frontier']+=1
                uid=fingerprint(project_code(facets))
                if uid in records:
                    continue
                row={'registered_in_archive':uid in known}
                records[uid]=row
                if stars is None:
                    stars=vertex_stars(rings)
                if not compatible(stars,facets):
                    row['stage']='incompatible initial spherical links'
                    continue
                fold=resolve_folds(facets,None)
                if fold is not None:
                    if fold['status']!='excluded':
                        raise ValueError('unexpected length-free positive geometry')
                    row.update(stage='contradiction from propagated folds',reason=fold['reason'])
                    continue
                readings=[]
                for face,traces in partial_pentagons(coded):
                    if not all(done and not tail for _,tail,done in traces):
                        raise ValueError('incomplete pentagon star of a closed map')
                    fans=tuple(head for head,_,_ in traces)
                    belt=lookup.get(fans)
                    readings.append(dict(face=face,belt=belt,closure_status=belts[belt]['closure_status'] if belt else 'absent',
                                 recorded_type=uid in belts[belt]['types'] if belt else False))
                row.update(stage='survives propagated folds',facets=facets,pentagons=readings)
                lengths,separator=intrinsic_lengths(facets)
                if lengths is None:
                    if not check_length_exclusion(facets,separator['dual']):
                        raise ValueError('face-length separator did not replay')
                    row['face_length_test']=separator
                else:
                    row['face_length_test']={'status':'feasible'}
    return counts,records


def run(args):
    meta=json.loads(args.screen.read_text())
    total=Counter()
    all_types={}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for counts,types in pool.map(screen_shard,args.streams):
            if types.keys()&all_types.keys():
                raise ValueError('same unrooted type in separate graph shards')
            total.update(counts)
            all_types.update(types)
    if total['stream']!=meta['counts']['retained_labelled_markings']:
        raise ValueError('incomplete input')
    stages=Counter(row['stage'] for row in all_types.values())
    result=dict(vertices=meta['vertices'],labelled=total,unrooted=stages,
                maps=dict(sorted(all_types.items())))
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(dict(labelled=total,unrooted=stages)))
    for uid,row in all_types.items():
        if 'pentagons' in row:
            print(uid,'archived',row['registered_in_archive'],[(b['belt'],b['closure_status']) for b in row['pentagons']])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('screen',type=Path)
    p.add_argument('streams',type=Path,nargs='+')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('-o','--output',type=Path,required=True)
    run(p.parse_args())

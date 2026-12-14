"""Find a smallest patch with a supported deformation, up to a face limit.

This measures how local the obstruction is. The optional archive audit
is independent of the generation and the decision of geometric existence.
"""
import gzip
import json
from collections import Counter
from pathlib import Path
from propagation import variables, patch_nullity, signed_nullity, edges, signature


def smallest(faces, limit):
    """Every varying length class requires all faces incident to that class."""
    c,z,p = variables(faces)
    free = set(c.values()).difference(*p)
    incidence = {x:set() for x in free}
    for i,(v,w) in enumerate(faces):
        for e in edges(v):
            if c[e] in free:
                incidence[c[e]].add(i)
    # All distinct unions of complete class neighborhoods within the limit.
    patches = {frozenset()}
    for block in incidence.values():
        patches.update([a | block for a in patches if len(a | block)<=limit])
    for subset in sorted(patches, key=lambda x:(len(x),sorted(x))):
        if 0<len(subset)<len(faces) and patch_nullity([faces[i] for i in subset]):
            return sorted(subset)


def main(out, limit=6):
    from compare import ARCHIVE, audit
    with gzip.open(ARCHIVE,"rt") as stream:
        records = json.load(stream)["types"]
    found = []
    by_size, by_d, by_p = Counter(), Counter(), Counter()
    for ref,record in sorted(records.items()):
        f = record['faces']
        p,u,r = audit(f)
        if not r or p+u>9 or signature(f)=='RRTTZZ':
            continue
        hit = smallest(f,limit)
        if hit:
            if signed_nullity(*variables(f)) <= (0 if p else 1):
                raise ValueError('patch variation missing on the whole map')
            by_d[12-p-u]+=1
            by_size[len(hit)]+=1
            by_p[bool(p)]+=1
            found.append(dict(id=ref, faces=hit))
    report=dict(scope="Recorded maps with R, Z and d >= 3, excluding RRTTZZ",
                face_limit=limit, maps_with_witness=len(found), no_P=by_p[False], with_P=by_p[True],
                by_size=dict(sorted(by_size.items())), by_d=dict(sorted(by_d.items())))
    print(report)
    (out/'local-rank.json').write_text(json.dumps(dict(**report,witnesses=found),indent=2)+'\n')


if __name__=='__main__':
    main(Path(__file__).resolve().parents[4]/'output/z-universal/strict/reductions')

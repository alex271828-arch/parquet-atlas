"""Erase 5-wheels and restore them without reading any catalogue masks."""
from pathlib import Path
import gzip, json
import fusion  # adds research to the module search path
from parquet_pass_b_vertex_parents import CoreTopology, remove_caps, clip
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint

OUT=Path(__file__).resolve().parents[2]/"output/b-universal"
ARCHIVE=OUT.parent/'parquet-pass-b-union/residual-core-codes.json.gz'

def wheels(t):
    """P has five corners of kind 566 or alternating 3535."""
    ok=set(t.optional)
    for s in t.stars:
        if sorted(t.label[d] for d in s)==[5,6,6]:
            ok.add(s[0])
    return [i for i in sorted(t.pentagons) if all(t.vid[d] in ok for d in t.faces[i])]

def reduce(code,check=True):
    t=CoreTopology(code)
    w=wheels(t)
    if not w:
        return code,()
    base,recipe=remove_caps(t,w)
    if check:
        assert not wheels(CoreTopology(base))
        assert restore(base,recipe['tips'])==code
    return base,tuple(sorted(recipe['tips']))

def restore(base,tips):
    if not tips: return base
    raw=clip(base,dict(tips=tips,contacts=[]))
    return contract(raw)[0]

def tips(t):
    return [s[0] for s in t.stars if len(s)==5 and all(t.label[d]==3 for d in s)]

def controls():
    with gzip.open(ARCHIVE) as f:
        data=json.load(f)
    for k,raw in data.items():
        code=tuple(map(tuple,raw))
        assert k==fingerprint(code)
        yield code

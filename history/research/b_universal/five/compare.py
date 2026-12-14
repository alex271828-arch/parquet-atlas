"""Optional comparison after certification. This is the only step using old B codes."""
import sys, json
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from audit import branch,base,phase,load_maps,OUT,CoreTopology
from census import summary

def compare(out):
    phase.install()
    obtained=load_maps(out/'certified.json.gz')
    bases=load_maps(out/'contributing-bases.json.gz')
    target={d for d in load_maps(OUT/'bases.json.gz') if branch(d)=='five words no metric'}
    control={c for c in load_maps(OUT/'small/certified.json.gz') if base(c) in target}
    alternative=load_maps(OUT/'from-z/certified.json.gz')
    assert not obtained&alternative
    assert bases==target and obtained==control
    index=json.loads((out/'parents.json').read_text())
    multiplicity=Counter(index)
    rows=[]
    triples=[]
    for i,d in enumerate(sorted(bases)):
        t=CoreTopology(d)
        if any(len(f)==3 and all(t.vid[d] in t.optional for d in f) for f in t.faces):
            triples.append(i)
        rows.append(dict(index=i,vertices=len(t.stars),pentagons=len(t.pentagons),
                         rectangles=t.label.count(4)//4,cores=multiplicity[i]))
    assert sum(x['cores'] for x in rows)==len(obtained)
    (out/'fibres.json').write_text(json.dumps(rows,indent=2)+'\n')
    summary(out/'comparison.json',dict(bases=len(bases),cores=len(obtained),same_full_base_codes=True,
        triangular_face_with_three_3535_corners=triples,
        same_full_core_codes=True,disjoint_positive_branch=True,five_word_total=len(obtained|alternative)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    compare(Path(sys.argv[1]) if sys.argv[1:] else OUT/'five')


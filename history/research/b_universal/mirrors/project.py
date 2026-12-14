"""Replay the exact strict certificates and project back to the angular bases."""

from pathlib import Path
import sys, gzip, json
from collections import Counter
from multiprocessing import get_context

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from census import OUT, dump_maps, load_maps, summary, phase, CoreTopology
from from_z import base
from replay import verify


def kind(b):
    t = CoreTopology(b)
    assert max(t.label) == 6
    tag = ("B" if any(len(f) == 5 and t.label[f[0]] != 5 for f in t.faces) else "") + (
        "H" if any(len(f) == 6 for f in t.faces) else ""
    )
    assert tag
    return tag


def run(dest):
    phase.install()
    cs = sorted(load_maps(dest / "survivors.json.gz"))
    assert set(cs) == load_maps(dest / "certified.json.gz")
    with get_context("fork").Pool(5) as pool:
        with gzip.open(dest / "proofs.jsonl.gz", "rt") as f:
            how = Counter(pool.imap(verify, zip(cs, f, strict=True), chunksize=16))
        assert how == Counter(strict=len(cs))
        bs = list(pool.imap(base, cs, chunksize=16))
    kept = set(bs)
    assert kept <= load_maps(dest / "reduced.json.gz")
    dump_maps(dest / "contributing-bases.json.gz", kept)
    ix = {b: i for i, b in enumerate(sorted(kept))}
    (dest / "parents.json").write_text(json.dumps([ix[b] for b in bs]) + "\n")
    summary(
        dest / "result.json",
        dict(
            bases=len(kept),
            cores=len(cs),
            bases_by_word=Counter(map(kind, kept)),
            cores_by_word=Counter(map(kind, bs)),
        ),
    )


if __name__ == "__main__":
    for d in sys.argv[1:]:
        run(Path(d))

"""Filter completed search results, then identify survivors by construction."""

import json
import sys
from collections import Counter
from pathlib import Path

from probe import key
from probe_links import reject as no_link
from probe_quads import reject as no_quad


def check(path):
    data = json.loads(path.read_text())
    if not all(r["trials"][0]["sampled_levels"] == 0 for r in data["results"]):
        raise ValueError("unfinished growth")
    counts = Counter()
    kept = []
    for fs in data.get("positive_length_maps", []):
        rejected, detail = no_quad(fs)
        if rejected:
            counts["quadrivalent transfer"] += 1
        elif no_link(fs):
            counts["joint link boxes"] += 1
        else:
            kept.append(fs)
    # No construction enters growth, length filtering or angular rejection.
    # Compare the survivors with independently proved positive constructions.
    from construct import construct, signature

    models, _ = construct()
    witnesses = {key(o["faces"]): o for o in models}
    matched, unresolved = [], []
    for fs in kept:
        witness = witnesses.get(key(fs))
        if witness:
            matched.append(
                dict(
                    faces=fs,
                    family=witness["family"],
                    construction=witness["construction"],
                )
            )
        else:
            unresolved.append(dict(faces=fs, signature=signature(fs)))
    summary = dict(
        nodes=sum(r["trials"][0]["visited"] for r in data["results"]),
        distinct=data["distinct_from_unsampled_roots"],
        positive_lengths=len(data.get("positive_length_maps", [])),
        rejected=counts,
        proved=len(matched),
        open=len(unresolved),
    )
    print(path.name, summary, flush=True)
    assert sum(counts.values()) + len(kept) == summary["positive_lengths"]
    path.with_suffix(".checks.json").write_text(
        json.dumps(
            dict(summary=summary, matched=matched, unresolved=unresolved), indent=2
        )
        + "\n"
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    for src in sys.argv[1:]:
        check(Path(src))

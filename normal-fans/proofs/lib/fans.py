"""Angular placements and exact construction witnesses shared by both searches."""

from pathlib import Path
from runpy import run_path
import json, sys

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base / "core"))
import special, validate, metric
from maps import canon

standard = run_path(str(base / "models/polygons.py"))["standard"]


def nodes(c):
    for ring in metric.cycles([d[1] for d in c]):
        yield tuple(c[i][0] for i in ring)


def compare(maps, prism_orders):
    """Use more chambers first. Every deletion requires an actual placement."""
    ids = {c: i for i, c in enumerate(maps)}
    hosts = {f"prism-{n}": canon(standard("prism", n)) for n in prism_orders}
    targets = {k: special.Target(c) for k, c in hosts.items()}
    placements = []
    winners = []
    for c in sorted(maps, key=lambda u: -special.Fan(u).chambers):
        assert metric.verify(c, {"kind": "propagated"})
        a = special.Fan(c)
        for k, b in targets.items():
            if a.chambers >= b.chambers or len(a.rings) > len(b.rings):
                continue
            image = b.embedding(a, False) or b.embedding(a, True)
            if image is not None:
                assert validate.check({"darts": c}, {"darts": hosts[k]}, image)
                placements.append((ids[c], k, image))
                break
        else:
            winners.append(c)
            hosts[ids[c]] = c
            targets[ids[c]] = special.Target(c)
    return winners, placements


def certified_models(prefix):
    """Check every chamber, equilibrium equation and exceptional side length."""
    equations = run_path(str(base / "models/lengths.py"))["equations"]
    lengths = json.loads((base / "models/witnesses.json").read_text())
    models = {}
    for name, c in special.models():
        if not name.startswith(prefix):
            continue
        assert metric.verify(c, {"kind": "propagated"})
        a = lengths[name]
        assert 2 * len(a) == len(c) and all(type(v) == int and v > 0 for v in a)
        assert all(sum(a[j] * b for j, b in row.items()) == r for row, r in equations(c))
        models[name] = canon(c)
    assert models and len(set(models.values())) == len(models)
    return models


def series_coarsenings():
    p = run_path(str(base / "models/series.py"))
    p["check"]()
    return {k: canon(c) for k, c in p["models"]()}

"""Build one self-contained worker from the angular bounds and polar link tables."""

from pathlib import Path
from shutil import copyfile
from functools import lru_cache
import argparse
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "ordinary/common"


# All menus come from the current search. Never assume a short alphabet.
def configure(residual, triangles):
    global alphabet, full, TRIANGLES
    alphabet = residual
    full = residual(11)
    TRIANGLES = list(triangles)
    assert {w for w in full if len(w) == 3} == set(TRIANGLES)
    triangle_table.cache_clear()


BRANCHES = ("free", "mixed", "triangle", "split", "support", "pivot")


def orientations(word):
    return {s[i:] + s[:i] for s in (word, word[::-1]) for i in range(len(s))}


def words(branch, n5):
    """Representatives up to cyclic shifts and reflections. ':' denotes 10."""
    if branch not in BRANCHES or type(n5) is not int or not 0 <= n5 <= 12:
        raise ValueError((branch, n5))
    if branch == "pivot" and not 9 <= n5 <= 11:
        raise ValueError("pivot requires 9, 10 or 11 nodes of order five")
    return alphabet(n5, free=branch == "free")


def excess(w):
    return 360 + sum(360 // (ord(k) - 48) - 180 for k in w) - 12 * w.count("5")


def roots(branch, n5):
    bank = words(branch, n5)
    if branch == "pivot":
        return TRIANGLES[:-1] + roots("free", n5)
    if branch != "free":
        return [w for w in TRIANGLES if w in bank]
    if n5 == 0:
        return ["33334", "33333"]
    if n5 == 12:
        return ["53333"]
    if 3 <= n5 <= 11:
        eligible = [min(orientations(w)) for w in bank if 0 < excess(w) <= 720 - 60 * n5]
        return sorted(eligible, key=lambda w: (-len(w), excess(w), w), reverse=True)
    priority = ("3335", "3345", "3435", "3445", "3356", "3536", "33335", "3355", "3535")
    return [
        min(s for s in orientations(w) if s[0] == "5")
        for w in sorted((w for w in bank if "5" in w), key=priority.index)
    ]


@lru_cache(maxsize=1)
def triangle_table():
    """Build cosine implications from the angular input once per invocation."""
    all_words = full
    oriented = sorted(set().union(*(orientations(w) for w in all_words)))
    data = " ".join([str(len(oriented)), *oriented]) + "\n"
    trials = HERE.parents[1] / "ordinary/worker/trials.py"
    return subprocess.run(
        [sys.executable, "-B", str(trials), "0"], input=data, text=True, stdout=subprocess.PIPE, check=True
    ).stdout


def exact_rows(bank):
    """Restrict exact angle-only cosine implications to the current words."""
    data = iter(triangle_table().splitlines())
    m, *original = next(data).split()
    assert int(m) == len(original)
    n = int(next(s for s in data if s.strip()))
    tags = {}
    for w in original:
        width = {3: 1, 4: n, 5: 2 * n * n}[len(w)]
        tags[w] = [next(data) for _ in range(width)]
        assert all(len(line.split()) == len(w) for line in tags[w])
    assert not any(s.strip() for s in data)
    assert set(original) == set().union(*(orientations(w) for w in full))
    return "\n".join([str(n)] + [line for w in bank for line in tags[w]]) + "\n"


def pack(out, branch, n5):
    """Write grow.cpp, headers and words. Return all required starting roots."""
    bank = sorted(set().union(*(orientations(w) for w in words(branch, n5))))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for f in [
        "trans.hpp",
        "dyadic.hpp",
        "compare.hpp",
        "gaps.hpp",
        "fast.hpp",
        "hull.hpp",
        "exact.hpp",
        "least.hpp",
        "jobs.hpp",
    ]:
        copyfile(SRC / f, out / f)
    for f in ["grow.cpp", "bound.hpp", "completion.hpp"]:
        copyfile(HERE / f, out / f)
    cfg = f"#define COUNT {n5}\n#define FAST\n"
    if branch != "free":
        cfg += "#define TRIANGLES\n"
    if branch == "mixed":
        cfg += "#define STALLED\n"
    if branch == "free" and 2 <= n5 <= 11:
        # Give priority to the edge with fewest potential neighbours. The
        # one-pole trick can leave many impossible gaps open with several poles.
        p = out / "grow.cpp"
        src = p.read_text()
        bias = "#elif COUNT > 0 && COUNT < 12"
        assert src.count(bias) == 1
        p.write_text(src.replace(bias, "#elif COUNT == 1"))
    if branch == "free" and 3 <= n5 <= 11:
        cfg += "#define ROOT_READINGS " + ",".join('"' + w + '"' for w in roots(branch, n5)) + "\n"
        copyfile(HERE / "excess.hpp", out / "excess.hpp")
        p = out / "grow.cpp"
        src = p.read_text()
        changes = {
            '#include "bound.hpp"': '#include "bound.hpp"\n#include "excess.hpp"',
            "  setup();": "  setup();\n  excess::setup();",
            "bool keep=star();": "bool keep=excess::least();",
        }
        for key, value in changes.items():
            assert src.count(key) == 1
            src = src.replace(key, value)
        p.write_text(src)
    if branch in ("split", "support", "pivot"):
        if branch == "split":
            cfg += "#define NOBAL\n"
        else:
            copyfile(HERE / "optional.hpp", out / "optional.hpp")
            p = out / "bound.hpp"
            src = p.read_text()
            at = "bool check(){"
            strict = "if(findeq(u)==findeq(v)||findeq(u)==findeq(w))return false;"
            assert src.count(at) == src.count(strict) == 1
            src = src.replace(at, '#include "optional.hpp"\n' + at)
            p.write_text(src.replace(strict, "if(contradiction(u,v,w))return false;"))
        copyfile(HERE / "split.hpp", out / "split.hpp")
        src = (out / "grow.cpp").read_text()
        old = '#include "bound.hpp"'
        at = "  if(!visit())return;"
        assert src.count(old) == src.count(at) == 1
        src = src.replace(old, old + '\n#include "split.hpp"')
        (out / "grow.cpp").write_text(src.replace(at, at + "\n  if(forcedSplit())return;"))
    if branch == "pivot":
        cfg += "#define ROOT_READINGS " + ",".join('"' + w + '"' for w in roots("free", n5)) + "\n"
        for name in ("excess.hpp", "pivot.hpp"):
            copyfile(HERE / name, out / name)
        p = out / "grow.cpp"
        src = p.read_text()
        changes = {
            '#include "bound.hpp"': '#include "bound.hpp"\n#include "pivot.hpp"',
            "  setup();": "  setup();\n  pivot::setup();",
            "bool keep=keepRoot();": "bool keep=pivot::keep(left,five);",
        }
        for key, value in changes.items():
            assert src.count(key) == 1
            src = src.replace(key, value)
        p.write_text(src)
    (out / "settings.hpp").write_text(cfg)
    data = " ".join([str(len(bank)), *bank]) + "\n"
    data += exact_rows(bank) if branch != "free" else "0\n"
    (out / "words").write_text(data)
    return roots(branch, n5)

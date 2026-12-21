"""Generate from the current menus and authenticate the completed growth jobs."""

from collections import Counter
from pathlib import Path
import gzip, hashlib, json, os, shutil, subprocess, sys, tempfile
from runpy import run_path
import search
from worker import kit

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
canon = run_path(str(OUT / "core/maps.py"))["canon"]
rings = run_path(str(OUT / "core/maps.py"))["rings"]
BASE = ("nop", "quads")


def read(file):
    return json.loads(Path(file).read_text())


def dump(path, obj):
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(obj, separators=(",", ":")) + "\n")
    os.replace(temp, path)


def ident(c):
    return "f" + hashlib.sha256(json.dumps(c, separators=(",", ":")).encode()).hexdigest()[:24]


def prepare(path, branch, n):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as folder:
        tmp = Path(folder)
        roots = kit.pack(tmp, branch, n)
        assert roots and len(set(roots)) == len(roots)
        for name in ("search.py", "dedup.cpp"):
            shutil.copyfile(HERE / name, tmp / name)
        search.write(tmp / "job.json", dict(name=f"{branch}-{n}", branch=branch, n5=n, roots=roots))
        if path.exists():
            if search.digest(path) != search.digest(tmp) or any(
                (path / f.name).read_bytes() != f.read_bytes() for f in tmp.iterdir()
            ):
                raise ValueError(
                    f"Job does not match current worker or input: {path}. Use a new output directory."
                )
        else:
            shutil.copytree(tmp, path)
    return path


def base_job(path, part, audit=False, regrow=False):
    cmd = [sys.executable, "-B", HERE / "base/generate.py", path, "--part", part]
    if regrow:
        cmd += ["--regrow"]
    elif audit:
        cmd += ["--audit"]
    subprocess.run(cmd, check=True)


def summary(c):
    k, n, o = zip(*c)
    nodes = list(rings(n))
    faces = list(rings([n[t] for t in o]))
    assert len(nodes) + len(faces) == len(c) // 2 + 2
    hist = Counter(map(len, faces))
    assert set(hist) <= {3, 4, 5}
    chamber = {d: i for i, r in enumerate(faces) for d in r}
    todo = [len(r) - 3 for r in faces]
    seen = [i for i, t in enumerate(todo) if not t]
    for i in seen:
        for d in faces[i]:
            j = chamber[o[d]]
            todo[j] -= 1
            if todo[j] == 0:
                seen.append(j)
    return dict(
        n5=sum(k[v[0]] == 5 for v in nodes),
        T=hist[3],
        Q=hist[4],
        P=hist[5],
        chambers=len(faces),
        walls=len(c) // 2,
        remaining=len(faces) - len(seen),
    )


def check(c, job):
    k, n, o = zip(*c)
    assert set(k) <= {3, 4, 5, 6, 8, 10} and set(n) == set(o) == set(range(len(c)))
    assert all(t != i and o[t] == i for i, t in enumerate(o))
    nodes = list(rings(n))
    at = {d: j for j, r in enumerate(nodes) for d in r}
    assert all(
        sum(360 // k[d] for d in r) == 360 and (len({k[d] for d in r}) == 1 or {k[d] for d in r} == {3, 6})
        for r in nodes
    )
    info = summary(c)
    b = job["branch"]
    assert info["n5"] == job["n5"] and info["P"] and bool(info["T"]) == (b != "free")
    if b == "mixed":
        assert info["remaining"]
    if any(len({i, *(at[o[d]] for d in v)}) != len(v) + 1 for i, v in enumerate(nodes)):
        return "multiple"
    pairs = set()
    for f in rings([n[d] for d in o]):
        w = "".join(chr(k[d] + 48) for d in f)
        assert w in job["words"]
        u = [at[d] for d in f]
        if len(set(u)) != len(f):
            return "repeat"
        for i, v in enumerate(u):
            for j in range(i - 1):
                if i - j == len(u) - 1:
                    continue
                pair = tuple(sorted((u[j], v)))
                if pair in pairs:
                    return "diagonal"
                pairs.add(pair)
    if any((at[d], at[o[d]]) in pairs for d in range(len(c))):
        return "chord"
    return "valid"


def records(path, deep=False, regrow=False):
    tag = path.name
    if tag in BASE:
        if deep or regrow:
            base_job(path, tag, deep, regrow)
        assert set(read(path / "audit.json")) == {tag}
        for c in read(path / "maps.json").values():
            yield canon(c)
        return
    if tag != "early":
        b, num = tag.split("-")
        n = int(num)
        prepare(path, b, n)
    done = read(path / "done.json")
    job = read(path / "job.json")
    assert done["code"] == search.digest(path) and done["job"] == job and tag == job["name"]
    db = search.database(path)
    try:
        queue, stats = search.audit(db, job, deep)
        assert not queue and all(done[k] == v for k, v in stats.items())
        if deep:
            with tempfile.TemporaryDirectory() as folder:
                tmp = Path(folder)
                shutil.copy(path / "dedup.cpp", tmp)
                assert search.collect(tmp, db, stats)["sha256"] == done["sha256"]
                assert gzip.decompress((tmp / "distinct.gz").read_bytes()) == gzip.decompress(
                    (path / "distinct.gz").read_bytes()
                )
    finally:
        db.close()
    if regrow and tag != "early":
        with tempfile.TemporaryDirectory() as folder:
            tmp = prepare(Path(folder) / tag, b, n)
            assert search.run(tmp, 1, 50000)
            repeat = read(tmp / "done.json")
            assert all(done[k] == repeat[k] for k in ("states", "distinct", "rooted", "sha256"))
    job["words"] = set((path / "words").read_text().splitlines()[0].split()[2 if tag == "early" else 1 :])
    digest = hashlib.sha256()
    total = 0
    count = Counter()
    last = None
    with gzip.open(path / "distinct.gz", "rb") as f:
        for line in f:
            digest.update(line)
            mult, *v = map(int, line.split())
            assert mult > 0 and len(v) % 3 == 0
            c = tuple(zip(*[iter(v)] * 3))
            assert last is None or last < c
            last = c
            if tag == "early":
                info = summary(c)
                branch = "triangle" if info["T"] else "free"
                kind = check(c, dict(n5=info["n5"], branch=branch, words=job["words"]))
                assert canon(c) == c and kind == "valid"
            else:
                kind = check(c, job)
            count[kind] += 1
            total += mult
            if kind == "valid":
                if deep:
                    assert canon(c) == c
                yield c
    assert (
        total == done["rooted"]
        and sum(count.values()) == done["distinct"]
        and digest.hexdigest() == done["sha256"]
    )
    print(tag, dict(count), flush=True)

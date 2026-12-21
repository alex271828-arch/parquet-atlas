"""Parallel closed-link screen."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse, json, subprocess, time, hashlib, os


def pack(c):
    k, n, o = zip(*c)
    edges = {}
    for d, t in enumerate(o):
        if d < t:
            edges[t] = edges[d] = len(edges) // 2
    lines = []
    seen = set()
    for d in range(len(n)):
        if d in seen:
            continue
        f = []
        j = d
        while j not in seen:
            seen.add(j)
            f.append(j)
            j = n[o[j]]
        assert j == d
        lines.append(
            "".join(chr(48 + k[t]) for t in f) + " " + " ".join(str(edges[t]) for t in f[-1:] + f[:-1])
        )
    return "0 " + str(len(lines)) + " " + str(len(edges) // 2) + "\n" + "\n".join(lines) + "\n"


def run(exe, maps, jobs):
    def work(key):
        data = pack(maps[key])
        row = subprocess.run([exe], input=data, text=True, stdout=subprocess.PIPE, check=True).stdout.split()
        tag, b, n, h = map(int, row[:4])
        assert tag == 0 and b in (0, 1) and len(row) == 4 + (0 if b else len(maps[key]) // 2)
        return dict(excluded=bool(b), boxes=n, depth=h, seed=list(map(float, row[4:])))

    result = {}
    start = time.monotonic()
    with ThreadPoolExecutor(jobs) as pool:
        for key, v in zip(maps, pool.map(work, maps), strict=True):
            result[key] = v
            if len(result) % 250 == 0:
                print(
                    "Intervals", len(result), "/", len(maps), round(time.monotonic() - start, 2), flush=True
                )
    return result


def compile_links(exe):
    subprocess.run(
        [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", Path(__file__).with_name("links.cpp"), "-o", exe],
        check=True,
    )

"""Exact geometric check for each representative emitted by the two-net sweep."""

from functools import lru_cache
from sweep import decode, OUT, Path, sys, json
from census import load_maps
from geometry import run, dot, REAL, cross
from h_exchange.exchange import strict_sphere
from multiprocessing import get_context


def check(fan):
    for i, j in fan:
        assert corner(i, j)
    strict_sphere(fan, coords)


@lru_cache(None)
def corner(i, j):
    return any(dot(coords[i], n) == 0 and dot(coords[j], n) == 0 for n in mirrors)


def check_pair(task):
    c, mask = task
    assert c == decode(mask, check)
    return 1


if __name__ == "__main__":
    dest = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "mirrors/two"
    coords, mirrors = run()
    masks = json.loads((dest / "masks.json").read_bytes())
    codes = sorted(load_maps(dest / "reduced.json.gz"))
    with get_context("fork").Pool(6) as pool:
        print(
            "Verified complete fans",
            sum(pool.imap(check_pair, zip(codes, masks, strict=True), chunksize=4)),
        )

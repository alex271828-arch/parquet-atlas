"""Optional comparison after the independent construction."""
from certify import HERE
from reduce_maps import key
from compare import ARCHIVE, audit
import gzip
import json

folder = HERE.parents[3] / "output/z-universal/strict/growth"
with gzip.open(ARCHIVE, "rt") as stream:
    old = {key(o["faces"]) for o in json.load(stream)["types"].values()
           if audit(o["faces"]) == (0, 0, True)}
new = [key(json.loads(line)["faces"]) for line in (folder / "types12.jsonl").read_text().splitlines()]
print(dict(archived=len(old), computed=len(new), missing=len(old-set(new)), extra=len(set(new)-old)))
if old != set(new) or len(new) != len(old):
    raise ValueError("catalogue difference")

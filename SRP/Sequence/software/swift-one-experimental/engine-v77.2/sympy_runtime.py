"""Installed symbolic runtime identity, computed once per normal process."""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sympy
from sympy.polys.domains import GROUND_TYPES


def source_manifest(root):
    root=Path(root)
    return {path.relative_to(root).as_posix():sha256(path.read_bytes()).hexdigest()
            for path in sorted(root.rglob('*.py'))
            if not {'tests','__pycache__'}&set(path.relative_to(root).parts)}


@lru_cache(maxsize=1)
def identity():
    files=source_manifest(Path(sympy.__file__).resolve().parent)
    raw=json.dumps(files,sort_keys=True,separators=(',',':')).encode()
    return dict(version=sympy.__version__,ground_types=GROUND_TYPES,
                source_count=len(files),source_sha256=sha256(raw).hexdigest())

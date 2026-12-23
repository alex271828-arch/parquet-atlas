"""Bind reusable outputs to input faces, source code, and numerical libraries."""
from pathlib import Path
import hashlib,json,importlib.metadata

def faces_hash(faces):
    return hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()

def fingerprint(kind):
    files=['exact_model.py','coverage.py','interval_constants.py','angle_intervals.py','provenance.py']
    if kind=='solver':files+=['algebraic.py','admissibility.py','symmetry.py','enumerate_finite.py']
    root=Path(__file__).parent
    data={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files}
    for p in ['python-flint','sympy','numpy','scipy','networkx']:
        data[p]=importlib.metadata.version(p)
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()

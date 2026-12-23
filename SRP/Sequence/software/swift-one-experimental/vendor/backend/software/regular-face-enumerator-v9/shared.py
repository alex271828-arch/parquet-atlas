"""Paths and source identity shared by the v9 command and its child workers."""
import hashlib
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
V8 = HERE.parent / 'regular-face-enumerator-v8'
sys.dont_write_bytecode = True
sys.path.append(str(V8))


def source_digest():
    digest = hashlib.sha256()
    paths = list(HERE.glob('*.py')) + list(V8.glob('*.py'))
    paths += list((V8/'universal_exact').glob('*.py'))
    paths += [HERE.parent/'srp-realizations-v0.1/exact_model.py',
              HERE.parent/'srp-realizations-v0.1/numerical_search.py',
              HERE.parent/'srp-realizations-v0.1/admissibility.py',
              HERE.parent/'srp-projection-experiment/endpoints.py',
              HERE.parent/'regular-face-staged-runner-adaptive-v7/metric_forms.py']
    for path in sorted(paths):
        digest.update(str(path.relative_to(HERE.parent)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()

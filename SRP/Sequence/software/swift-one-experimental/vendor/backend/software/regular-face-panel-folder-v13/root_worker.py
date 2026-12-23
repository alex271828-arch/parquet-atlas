"""Internal bounded worker. The calling process already holds the run directory lock."""
import json
from pathlib import Path
import sys
from time import monotonic

from roots import _enumerate


if __name__ == '__main__':
    data = json.loads(Path(sys.argv[1]).read_text())
    _enumerate(data['faces'],data['model'],Path(data['out']),max(1e-6,data['deadline']-monotonic()),
               data['identity'],data['cover'],data['reduction'])

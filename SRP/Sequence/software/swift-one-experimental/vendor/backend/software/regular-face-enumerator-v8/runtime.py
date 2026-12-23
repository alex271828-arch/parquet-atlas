"""Load the exact arithmetic runtime used by the tested v8 backend."""
import importlib
import os
from pathlib import Path
import sys


Z3_VERSION = (5, 3, 1, 0)


def load_z3():
    """Refuse silent fallback to the older runtime with a known false-UNSAT case."""
    if 'z3' not in sys.modules:
        configured = os.environ.get('SRP_V8_Z3_DIR')
        bundled = Path(__file__).resolve().parent.parent / 'srp-enumerator-v2' / 'dependencies'
        directory = Path(configured).expanduser() if configured else bundled
        if (directory / 'z3' / '__init__.py').is_file():
            sys.path.insert(0, str(directory))
    module = importlib.import_module('z3')
    if tuple(module.get_version()) != Z3_VERSION:
        main = getattr(sys.modules.get('__main__'), '__file__', None)
        own_main = main and Path(main).resolve().parent == Path(__file__).resolve().parent
        if own_main and not os.environ.get('SRP_V8_RUNTIME_REEXEC'):
            directory = Path(os.environ.get('SRP_V8_Z3_DIR',
                Path(__file__).resolve().parent.parent / 'srp-enumerator-v2' / 'dependencies'))
            if (directory / 'z3' / '__init__.py').is_file():
                environment = os.environ.copy()
                environment['SRP_V8_RUNTIME_REEXEC'] = '1'
                environment['PYTHONPATH'] = str(directory) + os.pathsep + environment.get('PYTHONPATH', '')
                os.execve(sys.executable, [sys.executable, *sys.argv], environment)
        found = '.'.join(map(str, module.get_version()))
        raise RuntimeError(
            f'v8 exact enumeration requires z3-solver 5.3.1.0, found {found}. '
            'Set SRP_V8_Z3_DIR to its installation directory before starting Python.'
        )
    return module

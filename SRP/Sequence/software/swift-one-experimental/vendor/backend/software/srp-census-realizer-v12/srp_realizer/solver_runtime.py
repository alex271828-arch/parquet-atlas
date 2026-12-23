"""Reject nonlinear solver versions known to make incorrect exclusions."""
import z3


MINIMUM_Z3_VERSION = (4, 16, 0)


def require_supported_z3():
    """Fail before enumeration when the installed exact solver is too old."""
    version = tuple(z3.get_version())
    if version[:3] < MINIMUM_Z3_VERSION:
        installed = '.'.join(map(str, version))
        raise RuntimeError(
            f'Z3 {installed} cannot be used for certified enumeration: versions '
            'older than 4.16.0 have produced incorrect nonlinear UNSAT results. '
            "Create or update this release's local .venv using the README setup "
            'instructions, then restart the run with .venv/bin/python. '
            'Do not reuse an older global Python environment.')
    return version

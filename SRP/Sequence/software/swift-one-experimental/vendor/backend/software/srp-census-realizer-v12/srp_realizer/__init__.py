"""Exact census realization; validate the required solver before any work."""
from .solver_runtime import require_supported_z3

require_supported_z3()

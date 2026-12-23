"""Verify installed dependencies, the compiled root reader and Swift source provenance."""
from hashlib import sha256
from importlib import metadata
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for line in (ROOT / "requirements.txt").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        name, expected = line.split("==")
        actual = metadata.version(name)
        if actual != expected:
            raise RuntimeError(f"{name} {actual} installed, expected {expected}")
    for program in ("sort", "cc", "c++"):
        if not shutil.which(program):
            raise RuntimeError(f"Missing {program}")
    import z3
    import flint
    if z3.get_version() != (5, 3, 1, 0):
        raise RuntimeError("Z3 Python and native library versions differ")
    print(f"Python {sys.version.split()[0]}, FLINT {flint.__FLINT_VERSION__}, Z3 {z3.get_version_string()}")
    source = ROOT / "output/universal-swift/all-002/SOURCE.sha256"
    lines = source.read_text().splitlines()
    for line in lines:
        expected, name = line.split("  ", 1)
        path = ROOT / name
        if "/srp-enumerator-v2/dependencies/z3/" in name:
            path = Path(z3.__file__).parent / path.name
        elif name == "software/universal-swift/universal-swift":
            path = ROOT / "provenance/launcher-as-run.txt"
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise RuntimeError(f"Reference source mismatch for {name}")
    print(f"Matched {len(lines)} Swift source hashes, including the original launcher and Z3 bindings.")
    sys.path.insert(0, str(ROOT / "software/swift-coordinates"))
    import atlas_api
    from one_parameter import roots_exact
    roots_exact.library()
    print("FLINT root reader loaded.")


if __name__ == "__main__":
    main()

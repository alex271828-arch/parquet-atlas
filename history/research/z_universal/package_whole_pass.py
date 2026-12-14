"""Build the standalone pass Z command from the same source manifest as the ledger."""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = HERE / 'whole_pass_sources.txt'
ENTRY = '''"""Run the whole vertex-star search using only the bundled sources."""
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

if __name__ == '__main__':
    with TemporaryDirectory(prefix='pass-z-source-') as tmp:
        with ZipFile(sys.argv[0]) as bundle:
            bundle.extractall(tmp)
        script = Path(tmp) / 'research/z_universal/star_census.py'
        args = [sys.executable, str(script), '--all', '--work-dir', str(Path.cwd() / 'pass-z-run')]
        raise SystemExit(subprocess.call(args + sys.argv[1:]))
'''


def package(output):
    output.parent.mkdir(parents=True, exist_ok=True)
    files = MANIFEST.read_text().splitlines() + [str(MANIFEST.relative_to(ROOT))]
    with NamedTemporaryFile('wb', dir=output.parent, delete=False) as f:
        temp = Path(f.name)
        f.write(b'#!/usr/bin/env python3\n')
        with ZipFile(f, 'w') as bundle:
            for name in ['__main__.py', *files]:
                source = ENTRY.encode() if name == '__main__.py' else (ROOT/name).read_bytes()
                # Fixed metadata makes independent builds byte-for-byte comparable.
                info = ZipInfo(name)
                info.compress_type = ZIP_DEFLATED
                bundle.writestr(info, source)
    temp.chmod(0o755)
    temp.replace(output)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    package(parser.parse_args().output)

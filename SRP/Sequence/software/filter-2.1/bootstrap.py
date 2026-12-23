"""Sent as text to a remote Python interpreter only on a user-initiated run."""
import base64
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zlib


def main():
    os.umask(0o077)
    packet = json.loads(zlib.decompress(base64.b64decode(sys.stdin.buffer.readline())))
    root = Path.home()/'.local/share/srp-filter-2.1'
    root.mkdir(parents=True, exist_ok=True)
    sources = root/'sources'
    sources.mkdir(exist_ok=True)
    files = packet['files']
    target = sources/hashlib.sha256(json.dumps(packet['hashes'], sort_keys=True).encode()).hexdigest()
    if not target.exists():
        with tempfile.TemporaryDirectory(dir=sources) as temp:
            folder = Path(temp)/'src'
            for name, encoded in files.items():
                part = Path(name)
                if part.is_absolute() or '..' in part.parts:
                    raise ValueError('invalid source path')
                path = folder/part
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(base64.b64decode(encoded, validate=True))
            folder.rename(target)
    for name, digest in packet['hashes'].items():
        if hashlib.sha256((target/name).read_bytes()).hexdigest() != digest:
            raise ValueError('remote source mismatch: ' + name)
    if packet['existing']:
        python = Path(packet['existing']).expanduser()
    else:
        venv = root/'venv'
        python = venv/'bin/python'
        marker = venv/'requirements.sha256'
        digest = packet['hashes']['requirements.txt']
        def install(*args):
            subprocess.run(args, check=True, stdin=subprocess.DEVNULL, stdout=sys.stderr)
        if not marker.exists() or marker.read_text().strip() != digest:
            install(sys.executable, '-m', 'venv', str(venv))
            install(str(python), '-m', 'pip', 'install', '--disable-pip-version-check',
                    '--only-binary=:all:', '-r', str(target/'requirements.txt'))
            marker.write_text(digest+'\n')
    for key in packet['threads']:
        os.environ[key] = '1'
    os.environ['PYTHONHASHSEED'] = '0'
    os.environ.pop('PYTHONPATH', None)
    command = [str(python), '-B', '-u', str(target/'worker.py'), str(packet['workers'])]
    if sys.platform == 'darwin' and shutil.which('caffeinate'):
        command = ['caffeinate', '-i', *command]
    os.chdir(target)
    os.execvp(command[0], command)


if __name__ == '__main__':
    main()

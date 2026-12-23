"""Check one completed Census 2.0 pass and lock the identity of its data and tools."""
import hashlib
import json
from importlib.metadata import version
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
VERSION = '2.1'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for buf in iter(lambda: f.read(2**20),b''):
            h.update(buf)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, obj):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n')
    temp.replace(path)


def resolve(source,n):
    path=source.expanduser().resolve()
    if path.is_file() and path.name=='candidates.jsonl':
        path=path.parent
    if (path/'run.json').is_file():
        path=path/f'pass-{n:02}'
    if path.name!=f'pass-{n:02}':
        raise ValueError(f'Select the Census 2.0 run root or its pass-{n:02} directory')
    return path


def bind(folder,n):
    path=folder/'candidates.jsonl'
    run=read(folder.parent/'run.json')
    receipt=folder.parent/'receipts'/(folder.name+'.json')
    if not receipt.is_file():
        raise ValueError('Census has not verified this pass. Missing '+str(receipt))
    stage=read(receipt)
    report=stage['report']
    summary=read(folder/'summary.json')
    if (run['version']!='2.0' or n not in run['plan'] or stage['run_id']!=run['run_id']
          or stage['stage']!=n or report['pass_number']!=n
          or summary['pass_number']!=n or summary['enumeration_exhausted'] is not True
          or report['enumeration_exhausted'] is not True or report['topology'] is not True
          or report['unique_ids'] is not True or not summary['candidates']
          or summary['candidates']!=report['candidates']
          or sha(folder/'summary.json')!=stage['evidence']['summary.json']):
        raise ValueError('Census summary, receipt and run identity disagree or are incomplete')
    digest=sha(path)
    if summary['catalogue_sha256']!=digest or report['catalogue_sha256']!=digest:
        raise ValueError('Census file differs from its verified digest')
    return dict(pass_number=n,run_id=run['run_id'],records=summary['candidates'],
                sha256=digest, receipt_sha256=sha(receipt))


def sources():
    files = [ROOT/'filter', ROOT/'requirements.txt',*ROOT.glob('*.py')]
    for folder in ROOT.glob('*_support'):
        files += [p for p in folder.iterdir() if p.suffix in {'.cpp','.hpp','.py','.inc'}]
    return {str(p.relative_to(ROOT)):sha(p) for p in sorted(files)}


def runtime():
    libs={}
    for line in (ROOT/'requirements.txt').read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        name,expected=line.split('==')
        libs[name]=version(name)
        if libs[name]!=expected:
            raise ValueError(f'Install {line} from requirements.txt')
    import flint
    libs['flint']=flint.__FLINT_VERSION__
    compiler=subprocess.check_output([os.getenv('CXX','c++'),'--version'],text=True)
    return dict(os=platform.system(),arch=platform.machine(),python=platform.python_version(),
                libraries=libs,compiler=compiler.splitlines()[0])

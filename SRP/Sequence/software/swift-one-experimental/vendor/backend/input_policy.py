"""Restrict project data consumed by a Python stage to its own input and output tree."""
import atexit
import json
import os
from pathlib import Path
import sys

_installed=False


def install():
    global _installed
    if _installed or 'SRP_RUN_DIRECTORY' not in os.environ:return
    _installed=True
    root=Path(__file__).resolve().parent
    project=root.parents[1] if root.parent.name=='outputs' and (root.parents[1]/'AGENTS.md').is_file() else root
    run=Path(os.environ['SRP_RUN_DIRECTORY']).resolve()
    face=Path(os.environ['SRP_FACE_SOURCE']).resolve()
    cache=Path(os.environ.get('SRP_SHARED_CACHE',root/'shared-cache')).resolve()
    programs={'.py','.pyc','.cpp','.c','.hpp','.h','.in','.dylib','.so'}
    data=set();denied=set()
    def audit(event,args):
        if event!='open' or not args or not isinstance(args[0],(str,bytes)):return
        flags=args[2] if len(args)>2 else 0
        if isinstance(flags,int) and flags&os.O_ACCMODE==os.O_WRONLY:return
        raw=os.fsdecode(args[0])
        if not raw or raw.startswith('<'):return
        p=Path(os.path.abspath(raw))
        if not p.is_relative_to(project):return
        p=p.resolve()
        if p==face or p.is_relative_to(run):
            if p==face or p.suffix not in programs:data.add(str(p))
        elif p.is_relative_to(cache/'kernels') or p.is_relative_to(cache/'regions') or p.is_relative_to(cache/'patterns'):
            data.add(str(p))
        elif p==root/'compatibility-manifest.json':return  # Immutable release source allowlist, never candidate data.
        elif p.is_relative_to(root) and p.suffix in programs:return
        else:
            denied.add(str(p))
            raise PermissionError(f'Face-list-only run cannot read other project data: {p}')
    def finish():
        record={'stage':sys.argv[0], 'pid':os.getpid(),'data_reads':sorted(data),'denied_reads':sorted(denied)}
        try:
            with (run/'data-reads.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
        except OSError:pass
    sys.addaudithook(audit);atexit.register(finish)


def configure(source,run):
    root=Path(__file__).resolve().parent
    os.environ['SRP_FACE_SOURCE']=str(source);os.environ['SRP_RUN_DIRECTORY']=str(run)
    # Subprocesses use the same policy; existing Python installations may add their normal libraries.
    prior=os.environ.get('PYTHONPATH','')
    os.environ['PYTHONPATH']=str(root/'startup')+(os.pathsep+prior if prior else '')
    os.environ['PYTHONDONTWRITEBYTECODE']='1'
    os.environ['OPENBLAS_NUM_THREADS']='1'
    os.environ['SRP_V8_Z3_DIR']=str(root/'software/srp-enumerator-v2/dependencies')
    temp=run/'tmp';temp.mkdir(exist_ok=True);os.environ['TMPDIR']=str(temp)
    install()

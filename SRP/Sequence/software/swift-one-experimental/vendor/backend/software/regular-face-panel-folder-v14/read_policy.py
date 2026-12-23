"""Log project inputs and restrict numerical data to this invocation's declared face source and run."""
import os
from pathlib import Path
import sys


class ProjectInputs:
    def __init__(self, workspace, face_source, run_dir):
        self.workspace=Path(workspace).resolve()
        self.face_source=Path(face_source).resolve()
        self.run_dir=Path(run_dir).resolve()
        self.active=False
        self.sources=set()
        self.data=set()
        self.denied=set()

    def audit(self,event,args):
        if not self.active or event!='open' or not args or not isinstance(args[0],(str,bytes)):
            return
        raw=os.fsdecode(args[0])
        if not raw or raw.startswith('<'):
            return
        flags=args[2] if len(args)>2 else 0
        if isinstance(flags,int) and flags&os.O_ACCMODE==os.O_WRONLY:
            return
        path=Path(raw).resolve()
        if not path.is_relative_to(self.workspace):
            return
        if path==self.face_source or path.is_relative_to(self.run_dir):
            self.data.add(str(path))
        elif path.suffix in ('.py','.pyc','.cpp','.hpp','.c','.h','.so','.dylib') or path.name in ('height_geometry.cpp.in','height_main.cpp.in'):
            self.sources.add(str(path))
        else:
            self.denied.add(str(path))
            raise PermissionError(f'Face-list-only mode cannot read other project data: {path}')

    def __enter__(self):
        sys.addaudithook(self.audit)
        self.active=True
        return self

    def __exit__(self,*exc):
        self.active=False

    def record(self):
        return dict(face_source=str(self.face_source),run_directory=str(self.run_dir),
                    project_data_reads=sorted(self.data),project_program_reads=sorted(self.sources),
                    refused_reads=sorted(self.denied),
                    scope='This Python process. Native command inputs and source hashes are recorded in the fold cover.')

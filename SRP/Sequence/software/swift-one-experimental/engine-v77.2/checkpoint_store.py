"""Atomic checkpoints referencing immutable, content-addressed body records.

write_state/read_state preserve the ordinary in-memory state shape. Callers must
not mutate a body after appending it to the bank. Strong identity references cache
its serialized bytes and digest, avoiding repeated serialization at every node.
Bodies are committed and synced before any checkpoint can reference them. A
failed checkpoint commit can leave harmless unreferenced body files. Restoration
checks every referenced body's SHA-256 before decoding JSON. No pickle or eval.
"""
from hashlib import sha256
import errno
import json
import os
from pathlib import Path
import re
import tempfile
import threading
from time import monotonic

SCHEMA='pde-checkpoint-store-v1'
_CACHE={}
_LOCK=threading.RLock()


def clear_cache():
    """Release strong references after a run, without changing persisted data."""
    with _LOCK: _CACHE.clear()


def _bytes(value):
    return (json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False,
                       allow_nan=False)+'\n').encode('utf-8')


def _sync_directory(directory):
    fd=os.open(str(directory),os.O_RDONLY)
    try:
        try: os.fsync(fd)
        except OSError as error:
            if error.errno not in (errno.EINVAL,errno.ENOTSUP): raise
    finally: os.close(fd)


def _atomic_write(path,raw):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.pending',dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as stream:
            stream.write(raw);stream.flush();os.fsync(stream.fileno())
        os.replace(name,path)
        _sync_directory(path.parent)
    finally:
        try: os.unlink(name)
        except FileNotFoundError: pass


def _directory(path): return path.with_name(path.stem+'.bodies')


def write_state(path,state):
    """Commit immutable bodies first, then atomically replace the small frontier."""
    began=monotonic();path=Path(path).resolve()
    if not isinstance(state,dict) or not isinstance(state.get('bank'),list):
        raise ValueError('Checkpoint state needs a list-valued bank')
    directory=_directory(path);directory.mkdir(parents=True,exist_ok=True)
    references=[];written=0;body_bytes=0;cached=0
    with _LOCK:
        for body in state['bank']:
            if not isinstance(body,dict): raise ValueError('Body record must be a JSON object')
            key=id(body);entry=_CACHE.get(key)
            if entry is not None:
                if entry['object'] is not body: raise AssertionError('Strong-reference identity cache mismatch')
                cached+=1
            else:
                raw=_bytes(body)
                entry=dict(object=body,raw=raw,digest=sha256(raw).hexdigest(),written_paths=set())
                _CACHE[key]=entry
            target=directory/(entry['digest']+'.json')
            if target not in entry['written_paths']:
                if target.exists():
                    if sha256(target.read_bytes()).hexdigest()!=entry['digest']:
                        raise ValueError('Immutable body file hash mismatch: '+str(target))
                else:
                    _atomic_write(target,entry['raw']);written+=1;body_bytes+=len(entry['raw'])
                entry['written_paths'].add(target)
            references.append(entry['digest'])
        rest={key:value for key,value in state.items() if key!='bank'}
        envelope=dict(storage_schema=SCHEMA,state=rest,bank_count=len(references),bank_refs=references)
        raw=_bytes(envelope)
        _atomic_write(path,raw)
    return dict(body_files_written=written,body_bytes_written=body_bytes,
                checkpoint_bytes=len(raw),cached_body_records=cached,seconds=monotonic()-began)


def read_state(path):
    """Verify and load referenced JSON bodies, or read a legacy inline bank."""
    path=Path(path).resolve();document=json.loads(path.read_bytes())
    if not isinstance(document,dict): raise ValueError('Checkpoint must be a JSON object')
    if 'storage_schema' not in document:
        if not isinstance(document.get('bank'),list): raise ValueError('Legacy checkpoint has no bank')
        return document
    if document['storage_schema']!=SCHEMA: raise ValueError('Unknown checkpoint storage schema')
    refs=document.get('bank_refs');state=document.get('state');count=document.get('bank_count')
    if (not isinstance(refs,list) or type(count) is not int or count!=len(refs) or
        not isinstance(state,dict) or 'bank' in state):
        raise ValueError('Invalid body-reference checkpoint')
    directory=_directory(path);loaded={};bank=[]
    with _LOCK:
        for digest in refs:
            if not isinstance(digest,str) or not re.fullmatch(r'[0-9a-f]{64}',digest):
                raise ValueError('Invalid immutable body digest')
            if digest not in loaded:
                target=directory/(digest+'.json');raw=target.read_bytes()
                if sha256(raw).hexdigest()!=digest: raise ValueError('Immutable body hash mismatch: '+str(target))
                body=json.loads(raw)
                if not isinstance(body,dict): raise ValueError('Immutable body is not a JSON object')
                loaded[digest]=body
                _CACHE[id(body)]=dict(object=body,raw=raw,digest=digest,written_paths={target})
            bank.append(loaded[digest])
    return dict(state,bank=bank)

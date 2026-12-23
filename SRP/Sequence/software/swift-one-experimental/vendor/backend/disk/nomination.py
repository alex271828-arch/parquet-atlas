"""Share the existing bounded first construction sweep without sharing domains."""
import fcntl
import hashlib
import json
from pathlib import Path
from time import monotonic
from flint import ctx


def save(path, data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)


def nominate(source, out, faces, lib, workers, screen):
    """The focus nomination schema and original shortlist order are unchanged."""
    from priority import seed
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    chosen=out/'nomination.json'
    expected=hashlib.sha256(source.read_bytes()).hexdigest()
    with (out/'.nomination.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not chosen.exists():
            t=monotonic()
            with ctx.workprec(160):plan,finalists,stats=seed(faces,lib,workers,screen)
            plans=[] if plan is None else [plan,*finalists]
            receipts={}
            for i,entry in enumerate(plans):
                name='primary.json' if i==0 else f'alternative-{i}.json'
                save(out/name,entry)
                receipts[name]=hashlib.sha256((out/name).read_bytes()).hexdigest()
            save(chosen,dict(input_sha256=expected,stats=stats,found=bool(plans),
                            seconds=monotonic()-t,proposals=receipts))
        record=json.loads(chosen.read_bytes())
        if record['input_sha256']!=expected:raise ValueError('Changed focus input')
        for name,h in record['proposals'].items():
            if Path(name).name!=name or hashlib.sha256((out/name).read_bytes()).hexdigest()!=h:
                raise ValueError('Changed focus proposal')
    return record

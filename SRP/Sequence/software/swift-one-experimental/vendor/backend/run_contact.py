"""Run the independent contact construction selected alongside a structural one."""
import argparse
import fcntl
from pathlib import Path
from time import monotonic

from contact_engine import supports
from receipts import contact_agenda, digest, load_lane, require
from reference import contact_search, read, report, save, software_identity


def run(source,out,workers):
    start=monotonic()
    source,out=Path(source).resolve(),Path(out).resolve()
    require(out.name=='contact' and source==out.parent/'input.json' and workers>=1,
            'contact worker requires its own portfolio directory')
    data=source.read_bytes()
    parent=read(out.parent/'manifest.json')
    faces=read(source)['faces']
    plan_hash=contact_agenda(out.parent,parent,data)
    require(parent['program_sha256']==software_identity() and supports(faces),'unsupported contact agenda')
    stamp=dict(input_sha256=digest(data),program_sha256=parent['program_sha256'],plan_sha256=plan_hash)
    out.mkdir(exist_ok=True)
    with (out/'.writer.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        path=out/'manifest.json'
        if path.exists():
            require(read(path)==stamp,'contact resume differs in input, source or agenda')
            if (out/'result.json').is_file() and read(out/'result.json')['global_search_complete']:
                require(load_lane(out.parent,'contact')['complete'],'invalid completed contact result')
                return 0
        else:
            require(all(p.name=='.writer.lock' for p in out.iterdir()),'unbound contact working directory')
            save(path,stamp)
        result=contact_search(source,out,workers)
        save(out/'evidence.json',{'contact/run.json':digest((out/'contact/run.json').read_bytes())})
        result['evidence'].append('evidence.json')
        return report(out,sorted(set().union(*faces)),result,start)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,required=True)
    args=parser.parse_args()
    raise SystemExit(run(args.input,args.out,args.workers))

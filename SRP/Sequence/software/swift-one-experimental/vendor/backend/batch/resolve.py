"""Enumerate one face list, including exact completion of a small surviving fold frontier."""
import argparse
import fcntl
import json
import math
import signal
from pathlib import Path
import subprocess
import sys
from time import monotonic

ENGINE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ENGINE))
from checkpoint_compatibility import engine_identity, publish_compatibility


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--seconds',type=float,default=600,help='soft allowance for this invocation (0: unlimited)')
    parser.add_argument('--rigid-region-cells',type=int,default=65536,help='Retained rigid-region cell limit; raise explicitly to continue a capped frontier')
    parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if args.workers<1 or args.rigid_region_cells<1 or not math.isfinite(args.seconds) or args.seconds<0:
        parser.error('Choose a positive worker count and a finite nonnegative allowance')
    engine_identity()
    source=args.input.resolve();directory=args.out.resolve(); start=monotonic()
    target=directory/'listing-result.json'; resume=args.resume

    def publish(result,terminal=False):
        output=dict(result,realizations_file=('terminal/' if terminal else '')+result['realizations_file'],
                    authoritative_result='terminal/result.json' if terminal else 'result.json')
        from proper_listing import publish_classes
        output=publish_classes(source,directory,output)
        encoded=(json.dumps(output,indent=2)+'\n').encode()
        if not target.exists() or target.read_bytes()!=encoded:
            tmp=target.with_suffix('.tmp');tmp.write_bytes(encoded);tmp.replace(target)
        print(f"{output['status'].upper()}  {output['accepted_count']}  {target}",flush=True)
        return 0 if output['global_search_complete'] else 3

    def check():
        from finish_fold_cells import finish
        with (directory/'.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            publish_compatibility(directory)
            public=json.loads((directory/'result.json').read_bytes())
            row=finish(directory,source)
            return publish(row,terminal=row['global_search_complete'] and not public['global_search_complete'])

    # Complete a committed open frontier before allocating another search turn.
    if resume and (directory/'result.json').exists():
        if check()==0:return 0
    while True:
        remaining=args.seconds-(monotonic()-start) if args.seconds else float('inf')
        if remaining<=0:return 3
        quantum=remaining if args.seconds else 0.0
        cmd=[sys.executable,'-B',str(ENGINE/'folder.py'),'--input',str(source),'--out',str(directory),
             '--workers',str(args.workers),'--seconds',str(quantum),'--finish-interval','180','--rigid-region-cells',str(args.rigid_region_cells)]
        if resume:cmd.append('--resume')
        child=subprocess.Popen(cmd)
        prior=signal.getsignal(signal.SIGTERM)
        def stop(_sig,_frame):
            if child.poll() is None:child.terminate()
        signal.signal(signal.SIGTERM,stop)
        try:
            code=child.wait()
        except KeyboardInterrupt:
            if child.poll() is None:child.terminate()
            child.wait()
            return 130
        finally:
            signal.signal(signal.SIGTERM,prior)
        if code not in (0,3):return code
        if code==0:
            return check()
        if check()==0:return 0
        if json.loads((directory/'result.json').read_bytes())['reason']!='Time allowance reached':return 3
        if not args.seconds or monotonic()-start<args.seconds:
            resume=True
        else:return 3

if __name__=='__main__':
    raise SystemExit(main())

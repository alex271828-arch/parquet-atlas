"""Pentagon-preserving pass Z procedure for R,Z and 3 <= d <= 9.

sources uses the complete vertex census to find all sources in one stratum.
open computes the closure of the specified sources and the independent boundary.
check replays all accepted and rejected proposals and checks coverage of the queue.
No command reads the old pass Z catalogue. Source completeness is a separate
claim from closure of the queue.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import saturate as s
from verify_openings import verify

HERE=Path(__file__).resolve().parent
BOUNDARY=s.ROOT/'seeds/boundary.jsonl'


def manifest(folder,work):
    """Verify that every proposal was considered and save the per-parent results."""
    summary=json.loads((folder/'summary.json').read_text())
    s.check(summary['keep_p'] and not summary['unfinished'] and not summary['decisions'].get('undecided'))
    parents={s.tag(r['faces']) for r in s.rows(BOUNDARY)+s.rows(folder/'types.jsonl')}
    tested={s.tag(r['faces']) for r in s.rows(folder/'proofs.jsonl')}
    proposed=set()
    records=[]
    for k in sorted(parents):
        r=json.loads((work/'keep-p'/(k+'.json')).read_text())
        s.check(r['parent']==k and r['complete'])
        s.check(all(s.tag(c['faces'])==v for v,c in r['next'].items()))
        proposed.update(r['next'])
        records.append(dict(parent=k,proposals=sorted(r['next'])))
    s.check(tested<=proposed<=parents|tested)
    s.check(len(records)==summary['expanded']==summary['parents'])
    (folder/'parents.jsonl').write_text(s.as_jsonl(records))


def check(folder,inputs):
    report,known=verify(folder,inputs)
    summary=json.loads((folder/'summary.json').read_text())
    s.check(summary['boundary']==BOUNDARY.name and summary['keep_p'])
    s.check(not summary['unfinished'] and not summary['decisions'].get('undecided'))
    parents={s.tag(r['faces']) for r in s.rows(BOUNDARY)}|known.keys()
    proposals=s.rows(folder/'parents.jsonl')
    s.check(len(parents)==len(proposals)==summary['expanded']==summary['parents'])
    s.check(parents=={r['parent'] for r in proposals})
    covered={k for r in proposals for k in r['proposals']}
    pairs={(r['parent'],k) for r in proposals for k in r['proposals']}
    tested={(r['parent'],s.tag(r['faces'])) for r in s.rows(folder/'proofs.jsonl')}
    s.check(tested<=pairs and covered<={k for _,k in tested}|known.keys())
    report.update(parents=len(parents),proposals=len(pairs),distinct=len(covered))
    text=json.dumps(report,indent=2)+'\n'
    (folder/'replay.json').write_text(text)
    print(text,end='')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    modes=p.add_subparsers(dest='action',required=True)
    for mode in ['sources','open','check']:
        a=modes.add_parser(mode)
        a.add_argument('output',type=Path)
        if mode!='check':
            a.add_argument('--work',type=Path,required=True,help='Use an empty directory for a fresh run')
            a.add_argument('--workers',type=int,default=4)
        if mode=='sources':
            a.add_argument('--d',type=int,choices=range(3,10),required=True)
        else:
            a.add_argument('--inputs',type=Path,nargs='+',required=True)
        if mode=='open':
            a.add_argument('--table',type=Path,help='Directory containing the generated angular table')
    a=p.parse_args()
    if a.action=='sources':
        subprocess.run([sys.executable,HERE/'rim_all.py','run',a.work,'--d',str(a.d),
                        '--workers',str(a.workers),'--output',a.output],check=True)
        from finish_terminals import run
        run(a.output,a.output,a.d,workers=a.workers,keep_p=True)
        return
    if a.action=='open':
        a.keep_p=True
        a.terminals=a.inputs
        a.seconds=0
        a.retry=True
        a.boundary=BOUNDARY
        s.run(a)
        manifest(a.output,a.work)
    check(a.output,a.inputs)


if __name__=='__main__':main()

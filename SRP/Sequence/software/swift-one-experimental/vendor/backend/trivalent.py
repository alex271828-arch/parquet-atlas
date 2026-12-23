"""Enumerate a complete chart of trivalent signs and anchored sphere choices."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from reference import read, report, save, software_identity
from trivalent_plan import plan

ROUTE = 'finite rigid-panel propagation'


def checksum(value):
    return sha256(json.dumps(value, sort_keys=True,separators=(',',':')).encode()).hexdigest()


def sign_word(chart, index):
    # A docked rim already fixes the global reflection by its positive height.
    word = [1] if chart['components'] and not chart.get('seed') else []
    bits = chart['sign_count'] - len(word)
    return word + [1 if index & (1 << k) else -1 for k in range(bits)]


def validate_partition(state, chart):
    decisions = state['decisions']
    if len(decisions)>chart['word_count']:
        raise ValueError('Too many trivalent assignments')
    positive = set()
    for i,row in enumerate(decisions):
        if row['word']!=sign_word(chart,i):
            raise ValueError('Skipped or repeated trivalent assignment')
        if row['status']=='admissible':
            if row['id']!=len(positive)+1:
                raise ValueError('Invalid trivalent body ID')
            positive.add(row['id'])
        elif row['status']=='duplicate':
            if row['id'] not in positive:
                raise ValueError('Unknown trivalent duplicate')
        elif row['status'] not in ('open','excluded') or not row.get('reason'):
            raise ValueError('Unaccounted trivalent word')
    if sorted(positive)!=[b['id'] for b in state['bodies']]:
        raise ValueError('Trivalent listing disagrees with the sign record')
    return chart['word_count']-len(decisions)+sum(row['status']=='open' for row in decisions)


def checkpoint(path,state):
    # Geometry may use integer vertex labels as dictionary keys. Hash the
    # JSON representation that will actually be read back from the checkpoint.
    payload=json.loads(json.dumps(state))
    save(path,dict(payload,sha256=checksum(payload)))


def restore(out,chart):
    state = read(out/'coverage.json')
    record_hash = state.pop('sha256')
    if checksum(state)!=record_hash or state['plan_sha256']!=checksum(chart):
        raise ValueError('Changed trivalent checkpoint or construction')
    return state


def run(source,out):
    from trivalent_geometry import classify_pose
    from trivalent_metric import metric_pose
    start=monotonic()
    raw=source.read_bytes()
    faces=json.loads(raw)['faces']
    chart=read(out/'plan.json')
    if chart!=plan(faces):
        raise ValueError('Trivalent construction does not match the face list')
    stamp=dict(input_sha256=sha256(raw).hexdigest(),program_sha256=software_identity(),plan_sha256=checksum(chart))
    manifest=out/'manifest.json'
    if manifest.exists() and read(manifest)!=stamp:
        raise ValueError('Different trivalent input, program or plan')
    save(manifest,stamp)
    statefile=out/'coverage.json'
    if statefile.exists():
        state=restore(out,chart)
        validate_partition(state,chart)
    else:
        state=dict(plan_sha256=stamp['plan_sha256'],decisions=[],bodies=[])
        checkpoint(statefile,state)
    for index in range(len(state['decisions']),chart['word_count']):
        word=sign_word(chart,index)
        tick=monotonic()
        status,points=metric_pose(faces,chart,word)
        row=dict(word=word,metric_seconds=monotonic()-tick)
        if status=='metric':
            tick=monotonic()
            status,info=classify_pose(faces,points)
            row['geometry_seconds']=monotonic()-tick
        else:
            info=points
        if status=='admissible':
            old=next((b for b in state['bodies'] if b['squared_distances_exact']==info['squared_distances_exact']),None)
            if old:
                row.update(status='duplicate',id=old['id'])
            else:
                info['id']=len(state['bodies'])+1
                state['bodies'].append(info)
                row.update(status='admissible',id=info['id'])
        elif status in ('excluded','open'):
            row.update(status=status,reason=info)
        else:
            raise ValueError('Unrecognized trivalent decision')
        state['decisions'].append(row)
        checkpoint(statefile,state)
        print(f"Sign word {index+1}/{chart['word_count']}: {row['status']}",flush=True)
    pending=validate_partition(state,chart)
    return report(out,sorted(set().union(*faces)),
                  dict(route=ROUTE,global_search_complete=pending==0,realizations=state['bodies'],
                       pending=pending,reason='Unresolved trivalent assignments' if pending else 'Every signed placement settled',
                       evidence=['plan.json','coverage.json']),start)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    raise SystemExit(run(args.input,args.out))

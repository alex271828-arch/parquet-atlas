"""Preselect follow-up timings to measure the effect of idle workers.

The reference runs used one root per work item. Revisit all censored
pilot cases that averaged under 16 cores and all three censored stratified
draws. Add controls for a completed search and an output-heavy search.
The retests are diagnostics. They are never pooled into the initial sample.
"""
import json
from argparse import ArgumentParser
from pathlib import Path


def plan(first, pilot):
    if len(first)!=17 or len(pilot)!=64:
        raise ValueError('incomplete initial measurements')
    rows = []
    def request(row, seconds):
        rows.append(dict(id=row['id'],group=row['group'],seconds=seconds))
    for r in first:
        if r['id'] in ('c21','s01'):
            request(r,20)
    for r in pilot:
        if not r['sewing_exhausted'] and r['cpu_equivalent']<16:
            request(r,10)
    for r in first:
        if r['id'].startswith('s') and not r['sewing_exhausted']:
            request(r,60)
    return dict(controls=[],samples=rows,stress=[])


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('stratified',type=Path)
    p.add_argument('pilot',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    sample=plan(json.loads(a.stratified.read_text())['rows'],json.loads(a.pilot.read_text())['rows'])
    a.output.write_text(json.dumps(sample,indent=2)+'\n')
    print('Retest', [(r['id'],r['seconds']) for r in sample['samples']])

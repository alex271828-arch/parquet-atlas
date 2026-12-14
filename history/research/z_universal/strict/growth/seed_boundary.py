"""Prepare all boundary seeds for R,Z present and 3 <= d <= 9.

No old pass Z archive is used. Inputs are the independently proved
branches, and the classified regular-faced lists used by seed_small.py.
The only bound on ancestors here is p <= 9. Deficit is not monotone.
On opening, each pentagon survives as a pentagon. Any residual target
has p <= 12-d <= 9, so every ancestor meets that bound. All other
strata are supplied below, including standard prism and antiprism cases.
The branch d=1 with rectangles is excluded by the rectangle-strip proof.

After seed_screen.py use one of two equivalent generation rules.

1. Start with screened.jsonl plus independently generated residual
   terminals. At each opening retain only R,Z targets with 3<=d<=9.
   A nonterminal target admits an elementary parent. If that parent is
   outside, it is one of the screened boundary maps. Otherwise induction
   on vertex count gives the parent.
2. Start with screened-terminals.jsonl plus independently generated
   residual terminals. Then allow all intermediate maps on the alphabet,
   including maps without R or Z. Every reduction chain can be continued
   to a terminal. The screening bound applies to every ancestor along
   the chain. Restricting intermediate maps to residual targets alone
   would not be justified in this second procedure.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from certify import check, links
from propagation import inspect
from reduce_maps import key, signature
from seed_small import OUT, ROOT, generate, jsonl

BASE = ROOT/'output/z-universal/strict'
BRANCHES = dict(equality=BASE.parent/'openings/types.jsonl',
                no_R_strict=BASE/'types.jsonl',
                d2=BASE/'rectangles/types.jsonl',
                d12=BASE/'growth/types12.jsonl',
                d11=BASE/'growth/d11/types11.jsonl',
                d10=BASE/'growth/d10/types10.jsonl')


def inventory(faces):
    _, fans = links(faces)
    sig = signature(faces)
    p = sig.count('P')
    u = sum(w == '33333' for w, _ in fans)
    d = 12-p-u
    check(d >= 0)
    if 'Z' not in sig:
        branch = 'no_Z'
    elif d == 0:
        branch = 'equality'
    elif 'R' not in sig:
        branch = 'no_R_strict'
    elif 3 <= d <= 9:
        branch = 'residual'
    else:
        branch = f'd{d}'
    return branch, d, p, u, len(fans)


def terminal(row):
    return inspect(row['faces'])['terminal']


def load(out, replay):
    for line, r in enumerate(generate(out, replay), 1):
        yield 'no_Z', line, r['faces']
    for family, path in BRANCHES.items():
        with path.open() as stream:
            for line, row in enumerate(stream, 1):
                yield family, line, json.loads(row)['faces']


def write(path, text, replay):
    if replay:
        check(path.read_text() == text)
    else:
        path.write_text(text)


def run(out, replay=False, workers=1):
    table = {name: dict(count=0, eligible=0, terminal=0)
             for name in ['no_Z', *BRANCHES]}
    available = []
    keys = set()
    for family, line, faces in load(out, replay):
        name, d, p, u, v = inventory(faces)
        check(name == family)
        table[name]['count'] += 1
        if p > 9:
            continue
        k = key(faces)
        check(k not in keys)
        keys.add(k)
        table[name]['eligible'] += 1
        available.append(dict(family=name, line=line, d=d, p=p, u=u, vertices=v, faces=faces))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for r, flag in zip(available, pool.map(terminal, available, chunksize=8)):
            r['terminal'] = flag
            table[r['family']]['terminal'] += flag
    seeds = [r for r in available if r['terminal']]
    report = dict(scope='Boundary of R and Z with 3 <= d <= 9, including the proved high deficits.',
                  constraint='p at most 9', families=table,
                  all_before_filter=sum(r['count'] for r in table.values()),
                  eligible=len(available), terminals=len(seeds))
    write(out/'boundary.jsonl', jsonl(available), replay)
    write(out/'boundary-terminals.jsonl', jsonl(seeds), replay)
    write(out/'boundary-summary.json', json.dumps(report, indent=2)+'\n', replay)
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    run(args.output, args.verify, args.workers)

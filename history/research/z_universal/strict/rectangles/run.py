"""Reproduce the rectangle results for d=1,2 from the alphabet and four sources."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def check_three(triples):
    """Read off the three choices at the remaining pentagon of the source."""
    sys.path.insert(0, str(HERE.parents[1] / 'openings'))
    from sources import source
    from orbits import symmetries
    faces, _ = source("Dodecahedron")
    pent = [set(v) for v, w in faces]
    edges = {(a, b) for vs, w in faces for a, b in zip(vs, vs[1:]+vs[:1])}
    choices = set()
    for i in range(len(pent)):
        for j in range(i):
            if pent[i] & pent[j]:
                continue
            bridges = {(a,b) for a in pent[i] for b in pent[j] if (a,b) in edges}
            if bridges:
                assert len(bridges) == 1
                choices.add((j,i))
    assert choices == {tuple(sorted((f[0], f[7]))) for _, f, _ in symmetries(faces)}
    free = {i for i, vs in enumerate(pent) if not vs & (pent[0] | pent[7])}
    assert free == {9, 10}
    assert any(f[0]==0 and f[7]==7 and f[9]==10 and sign==-1
               for _, f, sign in symmetries(faces))
    vs = faces[9][0]
    # An oriented Z has its short base on the face using the reverse edge.
    cycle = {(b,a) for a,b in zip(vs, vs[1:]+vs[:1])}
    observed = set()
    for line in triples:
        row = json.loads(line)
        assert row['path'] == [100, 0, 20, 101] and row['sites'][:2] == [0,7]
        assert row['sites'][2:] in ([], [9])
        strip = {(a,b) for a,b,k in row['strips'] if k == 'Z'}
        assert not strip or strip == cycle
        counts = Counter(tuple(sorted(w)) for vs,w in row['faces'])
        assert all(len(w) != 4 or any(w[k-1] == w[k] for k in range(4))
                   for vs, w in row['faces'])
        vertices = {v for vs,w in row['faces'] for v in vs}
        observed.add((len(row['sites']), len(strip), row['p'], row['u'],
                      counts[(3,3,3)], counts[(3,3,6,6)], len(vertices)))
    assert observed == {(2,0,10,0,8,2,26), (2,5,10,0,8,7,31), (3,0,9,1,13,2,27)}
    print('Dodecahedral path, reflection and three constructions verified.', flush=True)


def replay(out, workers, compare):
    out.mkdir(exist_ok=True, parents=True)
    py = sys.executable
    with TemporaryDirectory() as folder:
        for source in (HERE.parents[1]/'contraction/rectangles.cpp', HERE/'contacts.cpp'):
            binary = Path(folder) / source.stem
            subprocess.run(['c++', '-O2', '-std=c++17', source, '-o', binary], check=True)
            log = subprocess.check_output([binary], text=True)
            print(log.splitlines()[:2], flush=True)
            (out/(source.stem+'.txt')).write_text(log)
    for test in ('contacts_strip', 'ends', 'unmarked_z', 'unmarked_tri',
                 'ordinary_tip', 'trivalent_check', 'short'):
        subprocess.run([py, HERE/(test+'.py')], check=True)
    for driver in ('screen', 'inverse', 'collar'):
        cmd = [py, HERE/(driver+'.py'), '--output', out]
        if driver == 'inverse':
            cmd.extend(['--workers', str(workers)])
        subprocess.run(cmd, check=True)
    # The unified collar calculation includes all the one-mark cases.
    hist = Counter()
    triples = []
    for line in (out/'types.jsonl').read_text().splitlines():
        row = json.loads(line)
        r = 0
        short, rectangular = set(), set()
        for vs, w in row['faces']:
            r += (w[0] == 4)
            for i,x in enumerate(vs):
                edge = tuple(sorted((x,vs[i-1])))
                if w[i-1] == w[i] == 6:
                    short.add(edge)
                if w[i] == 4:
                    rectangular.add(edge)
        if len(short & rectangular) != 2 or row['p'] + row['u'] != 10 or row['p'] < 2:
            raise ArithmeticError(row['path'])
        hist[r] += 1
        if r == 3:
            if row['source'] != 'Dodecahedron':
                raise ArithmeticError(row['source'])
            triples.append(line)
    if hist != {1: 100, 3: 3}:
        raise ArithmeticError(hist)
    check_three(triples)
    (out/'three.jsonl').write_text(''.join(line+'\n' for line in triples))
    print('Constructed maps by rectangle count', dict(hist), flush=True)
    if compare:
        subprocess.run([py, HERE/'audit_strips.py', out], check=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path, default=HERE.parents[3]/'output/z-universal/strict/rectangles')
    cli.add_argument('--workers', type=int, default=4)
    cli.add_argument('--compare', action='store_true', help='compare with archived maps afterwards')
    args = cli.parse_args()
    replay(args.output, args.workers, args.compare)

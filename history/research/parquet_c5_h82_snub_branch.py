"""Count a specified H82 second-layer subfamily and replay the snub control.

Every old rim edge receives a separate panel with one or more fresh vertices.
An old rim vertex with two triangles may receive another wedge between its two
panels. Panels are unit regular T, R or P. Each quadrangular wedge is
either a square or an acute-rooted unit rhombus. There is no further contact.
The output counts coarse maps (arities) modulo reflections and rotations of
the root pentagon. The regular words certify one surviving choice per shape.
"""
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


PROJECT = Path(__file__).resolve().parents[1]
OUTPUT = PROJECT / 'output'


def pentagon_table(destination):
    belts = json.loads((OUTPUT / 'parquet-pass-5.json').read_text())['belts']
    rows = set()
    for row in belts.values():
        if 'open' in row['closure_status']:
            fs = tuple(map(tuple, row['fans']))
            for oriented in (fs, tuple(w[::-1] for w in fs[::-1])):
                rows.update(oriented[i:] + oriented[:i] for i in range(5))
    with destination.open('w') as out:
        print(len(rows), file=out)
        for row in sorted(rows):
            print(' '.join(' '.join(map(str, (len(w), *w))) for w in row), file=out)
    return len(rows)


def rooted_incidence(cycles):
    """Canonical edge-connected map with marked first face, including reflection."""
    def key(faces, shift):
        incident = {(a,b): i for i,f in enumerate(faces) for a,b in zip(f, f[1:] + f[:1])}
        assert len(incident) == sum(map(len, faces))
        queue = [(0, shift)]
        visited = {0}
        labels = {}
        code = []
        for i, start in queue:
            f = faces[i][start:] + faces[i][:start]
            code.append(tuple(labels.setdefault(v,len(labels)) for v in f))
            for a,b in zip(f,f[1:] + f[:1]):
                j = incident.get((b,a))
                if j is not None and j not in visited:
                    visited.add(j)
                    queue.append((j,faces[j].index(b)))
        assert len(visited) == len(faces)
        return tuple(code)
    return min(key(faces,i) for faces in (cycles,[f[::-1] for f in cycles]) for i in range(5))


def snub():
    with gzip.open(OUTPUT / 'parquet-pass-5-maps.jsonl.gz', 'rt') as rows:
        for data in map(json.loads,rows):
            roots = [i for i,b in data['pentagon_marks'] if b == 'H82']
            if len(data['faces']) == 92 and roots:
                break
        else:
            raise RuntimeError('snub control missing')
    f = [v for v,w in data['faces']]
    root = roots[0]
    ids = {root}
    for _ in range(2):
        vs = set().union(*(f[i] for i in ids))
        ids = {i for i,w in enumerate(f) if vs.intersection(w)}
    return [f[root]] + [f[i] for i in sorted(ids-{root})]


def run_variant(binary, domains, extra, control):
    command = [str(binary), '--optional-wedges', '--pentagon-domains', str(domains),
               '--symbolic-gram', *extra]
    result = subprocess.check_output(command, text=True)
    header, *faces = result.splitlines()
    fields = header.split()
    stats = [v for v in fields if '=' not in v]
    tags = dict(v.split('=') for v in fields if '=' in v)
    counters = ('angular_orbits', 'simple_disks', 'curvature', 'partial_gram',
                'parallel_transport', 'residual_pentagon_belts', 'symbolic_direction_gram')
    assert len(stats) == len(counters) and tags['snub'] == '1'
    assert rooted_incidence([list(map(int, f.split())) for f in faces]) == control
    result = dict(zip(counters, map(int, stats)))
    result['without_wedges'] = int(tags['no_wedge'])
    result['sole_no_wedge_panel_word'] = tags['no_wedge_example']
    return result


def main():
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        binary = folder / 'branch'
        domains = folder / 'pentagon_belts'
        n = pentagon_table(domains)
        subprocess.run(['c++', '-O3', '-std=c++17', '-pthread',
                        str(Path(__file__).with_suffix('.cpp')), '-o', str(binary)], check=True)
        control = rooted_incidence(snub())
        regular = run_variant(binary, domains, [], control)
        propagated = run_variant(binary, domains, ['--wedge-rhombi'], control)
    print(json.dumps(dict(
        parent='TTT TTT TTT TTT TTT',
        family='one unit regular T/R/P panel per edge, optional wedge, simple disk',
        rooted_symmetry='D5', residual_oriented_pentagon_belts=n, global_curvature_and_euler_checked=True,
        square_only_at_Q_wedges=regular, square_or_acute_rhombus_at_Q_wedges=propagated,
        snub_two_layer_incidence_verified=True,
    ), indent=2))


if __name__ == '__main__':
    main()

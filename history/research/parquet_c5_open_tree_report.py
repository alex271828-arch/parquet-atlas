"""Build the per-belt report from the long-base tests."""
from pathlib import Path
import gzip
import json
import shutil
import subprocess
import tempfile

OUT = Path(__file__).resolve().parents[1] / 'output'


def read(name):
    with gzip.open(OUT / f'parquet-c5-{name}.json.gz', 'rt') as src:
        return json.load(src)


def main():
    arrows = read('open-tree-layers')['belts']
    sizes = read('spoke-size-cycles')['belts']
    stars = read('z-spoke-continuations')['rows']
    boxes = read('spoke-rim-boxes')
    assert arrows.keys() == sizes.keys() == stars.keys()
    lines = [r"""\documentclass[10pt]{amsart}
\usepackage[margin=.78in]{geometry}
\usepackage{booktabs,longtable}
\title{Long-base cycles on the 245 open pentagon belts}
\date{}
\begin{document}\maketitle
Every $60^\circ$ trapezoid $Z$ points across its long base. Until a path
reaches another face type or a pair sharing its long base, each successive
long base strictly increases. A directed cycle of three or more is impossible.

\smallskip
The compulsory first layer around the marked pentagon has no such cycle
on any of the 245 belts. Up to symmetry all 65,010,376 raw first-layer
assignments pass. Propagating equal as well as strictly increasing spoke
lengths rejects 148,470 assignments on 32 belts. Replaying the saved
continuous rim tests on these belts preserves all 3,778 parameter boxes
examined. Each retains an assignment compatible with the spoke test.

\smallskip
In a separate test we mark one spoke whose outer endpoint initially meets
two first-layer faces and complete the face words at that vertex. The input
meets the local angle sum and spherical polygon inequalities. Of
31,269,842,800 such marked choices, 4,591,296 make an impossible $Z$ cycle
around the vertex. Other rim and metric conditions can exclude choices
already. Every belt remains open.

\smallskip
\emph{Layers} counts raw first-layer word orbits. \emph{Spoke cuts} counts
orbits excluded by comparing lengths all around the five corners.
\emph{Layers at risk} counts raw layer orbits having some spoke at which
a new vertex can create a forbidden long-base cycle. \emph{Star choices}
and \emph{Star cuts} count the marked vertex continuations before and
removed by that test. A layer can have several inequivalent marked spokes.

\small
\begin{longtable}{@{}lrrrrr@{}}
\toprule Belt & Layers & Spoke cuts & Layers at risk & Star choices & Star cuts\\
\midrule\endhead
\bottomrule\endfoot"""]
    totals = [0] * 5
    for key in sorted(arrows, key=lambda k: ('QUH'.index(k[0]), int(k[1:]))):
        a, c, s = arrows[key], sizes[key], stars[key]
        assert a['orbit_words'] == a['surviving_orbits'] == c['input']
        at_risk = sum(v for n, v in s['first_layers_by_vulnerable_spokes'].items() if int(n))
        values = (c['input'], c['rejected'], at_risk, s['before'], s['dead'])
        totals = [x+y for x,y in zip(totals, values, strict=True)]
        lines.append(' & '.join([key, *(f'{v:,}' for v in values)]) + r'\\')
    assert totals == [65010376, 148470, 1407214, 31269842800, 4591296]
    assert sum(r['before'] for r in boxes.values()) == sum(r['after'] for r in boxes.values()) == 3778
    lines += [r'\midrule Total & ' + ' & '.join(f'{v:,}' for v in totals) + r'\\',
              r'\end{longtable}\end{document}']
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/'census.tex').write_text('\n'.join(lines))
        subprocess.run(['tectonic', '--keep-logs', 'census.tex'], cwd=tmp, check=True)
        assert 'Overfull' not in (folder/'census.log').read_text()
        shutil.copyfile(folder/'census.pdf', OUT/'parquet-c5-open-tree-census.pdf')


if __name__ == '__main__':
    main()

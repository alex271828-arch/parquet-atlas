"""Package program sources and the raw C35 face list, omitting all previous results and caches."""
import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

V14=Path(__file__).resolve().parents[1]
OUT=V14.parent


def collect():
    paths={p for p in V14.glob('*.py') if not p.name.startswith('test_')}
    paths.update(p for p in (V14/'cover').iterdir() if p.suffix in ('.cpp','.py','.hpp'))
    paths.add(V14/'inputs/C35.json')
    # Keep the strip compiler and its input-independent geometric formulas.
    # These experiment directories also hold search results and generated code.
    strip=V14/'experiments/C37-strip'
    paths.update(strip/name for name in ('solve.py','plan.py','sample.py','compat.py','tail.cpp',
                                         'transfer.hpp','height_geometry.cpp.in','height_main.cpp.in'))
    fragment=V14/'experiments/C37-fragment'
    paths.update(fragment/name for name in ('orbit.py','frame_tail.cpp','smooth_native.py','smooth_motion.cpp'))
    paths.add(V14/'experiments/C37-metric/link_ranges.py')
    v13=OUT/'regular-face-panel-folder-v13'
    paths.update(v13/n for n in ('compiler.py','schedule.py','roots.py','root_worker.py','fixed_seed.py',
                                 'univariate.py','twofold.py','rim_pins.py'))
    v12=OUT/'regular-face-fold-intersections-v12'
    for rel in ('planner/plan.py','experiments/panel-strategy/incidence.py','experiments/pentagon-fragment/plan_fragment.py',
                'experiments/pentagon-fragment/fold_fragment.py','experiments/contact-algebra/contact_bridge.py',
                'exact_pair.py','cover/search.py','experiments/contact-seed-patch/two_contacts.py',
                'experiments/contact-seed-patch/certify.py','experiments/pentagon-assembly/strips.py',
                'experiments/pentagon-assembly/release/recognize.py',
                'experiments/pentagon-assembly/release-proper/strip_cover.cpp'):
        paths.add(v12/rel)
    paths.update((v12/'assembly').glob('*.py'))
    for name in ('regular-face-enumerator-v8','regular-face-enumerator-v9'):
        paths.update((OUT/name).glob('*.py'))
    paths.update((OUT/'regular-face-enumerator-v8/universal_exact').glob('*.py'))
    paths.update((OUT/'regular-face-staged-runner-adaptive-v7/native').glob('*kernel.hpp'))
    for rel in ('regular-face-structural-v11/algebra/fold_circuit.py','regular-face-structural-v11/algebra/obstruction.py',
                'regular-face-structural-v11/signs.py','regular-face-algebraic-v10/frames/holonomy.py',
                'srp-realizations-v0.1/exact_model.py','srp-realizations-v0.1/numerical_search.py',
                'srp-realizations-v0.1/admissibility.py','srp-projection-experiment/endpoints.py',
                'regular-face-staged-runner-adaptive-v7/metric_forms.py'):
        paths.add(OUT/rel)
    return sorted(paths)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(args.out,'w',ZIP_DEFLATED) as archive:
        archive.writestr('RUN.md','''# Source-only panel solver

Use the project Python 3.10 runtime, python-flint, SymPy, NumPy, SciPy, NetworkX, z3-solver 5.3.1.0 and a C++17 compiler.
Point SRP_V8_Z3_DIR at the directory containing the pinned z3 Python package if needed.

```sh
cd outputs/regular-face-panel-folder-v14
python3.10 -B folder.py --input inputs/C35.json --out runs/from-faces
```

A fresh destination computes its own fragment, fold cover, and whole-body result.
''')
        for f in collect():
            archive.write(f,'outputs/'+str(f.relative_to(OUT)))

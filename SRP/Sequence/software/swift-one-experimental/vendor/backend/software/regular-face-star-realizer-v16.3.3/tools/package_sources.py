"""Program inventory shared by v16.3.3 run fingerprints and the release archive."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

RELEASE=Path(__file__).resolve().parents[1]
OUTPUTS=RELEASE.parent
V14=OUTPUTS/'regular-face-panel-folder-v14'


def program_sources():
    """The same program-file inventory is used for run fingerprints and release."""
    prior=V14/'tools/source_bundle.py'
    spec=spec_from_file_location('_v16_point_release_dependencies',prior)
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    paths={p for p in module.collect() if p.suffix!='.json'}
    paths.update((prior,Path(__file__).resolve()))
    paths.update(RELEASE.glob('*.py'))
    for folder in ('paired','paired/cover','strip','star_geometry'):
        paths.update(p for p in (RELEASE/folder).glob('*') if p.suffix in ('.py','.cpp','.hpp','.in'))
    paths.add(OUTPUTS/'regular-face-fold-intersections-v12/experiments/contact-seed-patch/discover.py')
    paths.update(V14/'experiments/C37-metric'/name for name in ('exposure.py','build_bank.py'))
    ring=OUTPUTS/'regular-face-algebraic-v10'
    paths.update(ring/path for path in (
        'pipeline.py','family.py','ring/ring.py','ring/prove_ring.py','ring/cyclic_rank.py',
        'ring/jet_proof.py','frames/construct_body.py','frames/uniform_ring.py',
        'frames/pole_projection.py','distances/docking.py'))
    algebra=OUTPUTS/'srp-realizations-v0.1'
    paths.update(algebra/path for path in (
        'algebraic.py','symmetry.py','enumerate_finite.py','provenance.py','coverage.py',
        'interval_constants.py','angle_intervals.py'))
    return sorted(paths)


if __name__=='__main__':
    from point_release import main
    main()

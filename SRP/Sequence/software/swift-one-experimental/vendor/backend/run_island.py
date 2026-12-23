"""Run an independently discovered finite island construction on the normalized face list."""
import argparse
import hashlib
from pathlib import Path
from time import monotonic

from island_growth import plan, solve
from reference import read, report, save, software_identity


def run(source, out):
    start = monotonic()
    faces = read(source)['faces']
    construction = read(out/'plan.json')
    if construction != plan(faces):
        raise ValueError('The finite island construction does not match the input')
    work = out/'work'
    work.mkdir(exist_ok=True)
    result = solve(faces, construction, work, seconds=0)
    evidence = ['plan.json', *['work/'+filename for filename in result['evidence']]]
    def checksum(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    save(out/'manifest.json', dict(input_sha256=checksum(source), program_sha256=software_identity(),
                                   evidence_sha256={name:checksum(out/name) for name in evidence}))
    result.update(route='finite island growth', evidence=evidence)
    return report(out, sorted(set().union(*faces)), result, start)


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('input', type=Path)
    args.add_argument('out', type=Path)
    options = args.parse_args()
    raise SystemExit(run(options.input, options.out))

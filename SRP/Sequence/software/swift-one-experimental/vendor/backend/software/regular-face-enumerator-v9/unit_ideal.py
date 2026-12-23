"""Optional exact metric obstruction over the regular-face number field.

The accepted result is an explicit identity sum(U_i*f_i)=1 in characteristic
zero. It excludes every metric solution independently of admissibility. Other
outcomes leave the entire residual search available to the caller.
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
from time import monotonic


def executable():
    local = shutil.which('Singular')
    if local:
        return local
    pattern = 'SageMath*.app/Contents/Frameworks/Sage.framework/Versions/*/local/bin/Singular'
    return next((str(p) for p in sorted(Path('/Applications').glob(pattern)) if p.is_file()),None)


def _coefficient(vector):
    terms = []
    for power,raw in enumerate(vector):
        value = Fraction(raw)
        if value:
            terms.append(f'({value})'+(f'*a^{power}' if power else ''))
    return '('+'+'.join(terms)+')' if terms else '0'


def _form(row, variables):
    terms = []
    for key,coefficient in row.items():
        index = int(key)
        if index < -1 or index >= variables:
            raise ValueError('Invalid reduced variable index')
        terms.append(_coefficient(coefficient)+(f'*x{index}' if index>=0 else ''))
    return '('+'+'.join(terms)+')' if terms else '0'


def _equations(reduction):
    count = reduction['variables']
    field = reduction['field']['polynomial']
    domain = '(0,a)' if field else '0'
    variables = ','.join(f'x{i}' for i in range(count))
    lines = [f'ring R={domain},({variables}),dp;']
    if field:
        lines.append(f'minpoly={_coefficient(field)};')
    size = len(max(reduction['faces'],key=len))
    turn = _coefficient(reduction['turns'][str(size)])
    equations = []
    for chord in reduction['chords']:
        x,y,z = (_form(row,count) for row in chord['delta'])
        target = _coefficient(chord['target'])
        equations.append(f'{x}^2+{y}^2+{z}^2+{turn}*{x}*{y}-{target}')
    lines.append('ideal I=\n'+',\n'.join(equations)+';')
    return '\n'.join(lines)+'\n'


_UNIT_SEARCH = '''
ideal G=std(I);
if (size(G)==1 && G[1]==1) {
  ideal J=1;
  matrix U=lift(I,J);
  if (matrix(I)*U==matrix(J)) {
    write(":w cofactors.txt",string(U));
    print("AFFINE_UNIT_IDENTITY");
  }
}
quit;
'''


def search(reduction, out, seconds):
    """Run one bounded search from a fresh reduction, saving original evidence."""
    if not math.isfinite(seconds) or seconds<=0:
        raise ValueError('The optional algebraic search requires a positive finite time allowance')
    began = monotonic()
    out = Path(out)
    out.mkdir(parents=True,exist_ok=False)
    data = json.dumps(reduction,sort_keys=True,separators=(',',':')).encode()
    result = dict(schema='srp-v9-unit-ideal-1',status='unresolved',global_search_complete=False,
                  reason='unfinished',variables=reduction.get('variables',0),equations=len(reduction.get('chords',[])),
                  reduction_sha256=hashlib.sha256(data).hexdigest(),seconds_limit=seconds,
                  independent_certificate_replay=False,classification_status='provisional')

    def finish(reason):
        result.update(reason=reason,seconds=monotonic()-began)
        tmp = out/'result.json.tmp'
        tmp.write_text(json.dumps(result,indent=2)+'\n')
        tmp.replace(out/'result.json')
        return result

    (out/'reduction.json').write_bytes(data+b'\n')
    if reduction.get('schema')!='srp-affine-reduction-1' or reduction.get('inconsistent') or not result['variables'] or not result['equations']:
        return finish('no_nonlinear_reduced_system')
    binary = executable()
    if not binary:
        return finish('Singular_unavailable')
    equations = _equations(reduction)
    (out/'problem.sing').write_text(equations)
    (out/'search.sing').write_text(equations+_UNIT_SEARCH)
    remaining = seconds-(monotonic()-began)
    if remaining<=0:
        return finish('time_limit')
    try:
        with (out/'algebra.log').open('w') as stream:
            run = subprocess.run([binary,'-q','search.sing'],cwd=out,stdout=stream,stderr=subprocess.STDOUT,
                                 timeout=remaining,check=False)
    except subprocess.TimeoutExpired:
        return finish('time_limit')
    except OSError as error:
        result['detail'] = str(error)
        return finish('Singular_unavailable')
    log = (out/'algebra.log').read_text(errors='replace').splitlines()
    cofactors = out/'cofactors.txt'
    if run.returncode==0 and 'AFFINE_UNIT_IDENTITY' in log and cofactors.is_file() and cofactors.stat().st_size:
        result.update(status='absence',global_search_complete=True,identity='sum(U_i*f_i)=1',
                      cofactor_file='cofactors.txt')
        return finish('exact_unit_identity')
    return finish('no_unit_identity_obtained')


if __name__ == '__main__':
    import argparse
    from affine_reduction import build_reduction
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--seconds',type=float,default=60)
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    print(json.dumps(search(build_reduction(data['faces']),args.out,args.seconds)))

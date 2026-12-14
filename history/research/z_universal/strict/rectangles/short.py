"""Small triangulation check after erasing a rectangular frustum."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from ends import Q, arb
from pent_checks import A

L = A(1 / arb(3).sqrt())
if not Q('4353', L, -1) < 32 or not Q('4363', L, -1) < 32:
    raise ArithmeticError('last corner')

source = Path(__file__).resolve().parents[3] / 'vendor/plantri55/plantri.c'
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / 'plantri'
    subprocess.run(['cc', '-O2', source, '-o', exe], check=True)
    maps = subprocess.check_output([exe, '-am4', '11'], text=True).splitlines()
    for line in maps:
        n, graph = line.split()
        degrees = sorted(map(len, graph.split(',')))
        if int(n) != 11 or len(degrees) != 11 or sum(degrees) != 54 or degrees[0] < 4:
            raise ValueError(line)
        if degrees == [4]+[5]*10:
            raise ArithmeticError(line)
    if len(maps) != 34:
        raise ValueError(len(maps))
    print('Checked 34 triangulations. None has degrees 4,5^10.')

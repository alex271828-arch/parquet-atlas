"""Check the Johnson portion of the classification using only face cycles."""
from collections import defaultdict
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Enable assertions")

source = Path(__file__).resolve().parents[2] / 'sde17/patches/source'
found, seen = {}, set()
for path in sorted(source.glob('JohnsonPage*.html')):
    for block in path.read_text().split('<DIV name="miniConvex">')[1:]:
        j = int(re.search(r'\(J(\d+)\)', block)[1])
        assert j not in seen
        seen.add(j)
        fields = dict(re.findall(r'class=(\w+) value="([^"]*)"', block))
        faces = [r.replace('#', '').split() for r in fields['Faces'].split(',')]
        stars = defaultdict(list)
        for face in faces:
            for v in face:
                stars[v].append(len(face))
        assert len(stars) + len(faces) == 2 + sum(map(len, faces)) // 2
        if {len(f) for f in faces} <= {3, 5}:
            p = sum(len(f) == 5 for f in faces)
            u = sum(w == [3]*5 for w in stars.values())
            if p:
                found[j] = p, u
                print(f'J{j}: p={p}, u={u}, sum={p+u}')
assert seen == set(range(1, 93))
assert found == {2:(1,1), 11:(1,6), 34:(12,0), 48:(12,0), 58:(11,1),
                 59:(10,2), 60:(10,2), 61:(9,3), 62:(2,2), 63:(3,0), 64:(3,0)}
print("All 92 Johnson solids checked.")

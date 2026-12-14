"""Historical cross-check on the filtered list. Outside the unified collar proof."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def check_one_mark(out):
    """Orient both flanks from the marked side. Check all one-mark rows."""
    patterns = {
        4: ('4336', '4335', '4335'), 5: ('4336', '4353', '4353'),
        6: ('4336', '4363', '4363'), 8: ('466', '4353', '4353'),
        15: ('4336', '4336', '43333'), 25: ('4336', '4353', '43333'),
        31: ('4336', '4363', '43333'), 34: ('466', '43333', '43333'),
        41: ('4336', '43333', '43333')
    }
    proof = {}
    for row in json.loads((out/'single.json').read_text())['collars']:
        w = row['fans']
        marks = [i for i in range(4) if w[i][1] == w[(i+1)%4][-1] == '6']
        assert len(marks) == row['short']
        if not marks:
            continue
        [i] = marks
        def reverse(fan):
            return fan[0] + fan[:0:-1]
        first, second = reverse(w[i]), w[(i+1)%4]
        assert first == second
        far = {w[i-1], reverse(w[(i+2)%4])}
        [key] = [k for k,(a,b,c) in patterns.items() if a == first and far == {b,c}]
        assert key not in proof
        proof[key] = dict(fans=w, aligned=patterns[key])
    assert proof.keys() == patterns.keys()
    for k in (15,31):
        a,b,c = patterns[k]
        assert b.replace('6','33') == c == '43333'
        proof[k]['exclusion'] = 'zero fold'
    with TemporaryDirectory() as temp:
        exe = Path(temp)/'one_mark'
        subprocess.run(['c++','-std=c++20','-O3',HERE/'one_mark.cpp','-o',exe], check=True)
        lines = subprocess.check_output([exe], text=True).splitlines()
    for line in lines:
        k, nodes, leaves, level = map(int, line.split())
        assert 'exclusion' not in proof[k] and nodes == 2*leaves-1 and leaves > 0
        proof[k].update(exclusion='local fold test', nodes=nodes, leaves=leaves,
                        max_bisections=level)
    assert all('exclusion' in rec for rec in proof.values())
    total = sum(rec.get('leaves',0) for rec in proof.values())
    report = dict(excluded=len(proof), remaining=0, terminal_boxes=total, rows=proof)
    (out/'one_mark.json').write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print('One-mark collars excluded', len(proof), 'terminal boxes', total, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    out = HERE.parents[3]/"output/z-universal/strict/rectangles"
    subprocess.run([sys.executable, HERE/"single.py", "--output", out], check=True)
    check_one_mark(out)

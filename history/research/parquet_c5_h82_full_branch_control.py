"""Print the genuine snub second layer in the native H82 seed numbering."""
import gzip
import json
from pathlib import Path

out = Path(__file__).resolve().parents[1] / 'output'
with gzip.open(out / 'parquet-pass-5-maps.jsonl.gz', 'rt') as stream:
    for line in stream:
        body = json.loads(line)
        marks = [f for f, w in body['pentagon_marks'] if w == 'H82']
        if len(body['faces']) == 92 and marks:
            break
    else:
        raise ValueError('missing snub')
faces = [f for f, _ in body['faces']]
dart = {(a,b): (i,j) for i,f in enumerate(faces) for j,(a,b) in enumerate(zip(f,f[1:]+f[:1]))}
root = faces[marks[0]]
target_id = dict(enumerate(root))
seed = [list(range(5))] + [[(i+1)%5,i,5+2*i] for i in range(5)]
for i in range(5):
    seed.extend([[i,5+2*((i+4)%5),6+2*i],[i,6+2*i,5+2*i]])
first = []
for native in seed:
    f,p = dart[target_id[native[0]],target_id[native[1]]]
    mapped = faces[f][p:]+faces[f][:p]
    assert len(mapped) == len(native)
    for i,v in zip(native,mapped):
        assert target_id.setdefault(i,v) == v
    first.append(f)
assert len(set(first)) == 16 and len(set(target_id.values())) == 15
local = {v:i for i,v in target_id.items()}
region = set(local)
second = [i for i,f in enumerate(faces) if i not in first and region.intersection(f)]
assert len(second)==15
print(len(seed)+len(second))
for f in seed:
    print(len(f),*f)
for i in second:
    v = [local.setdefault(k,len(local)) for k in faces[i]]
    print(len(v),*v)

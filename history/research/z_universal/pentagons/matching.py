"""Independent check of simultaneous contractions by local choices alone.

The long bases, pentagons, A and triangles stay positive. A Z chooses
to lose its short base or both legs. An R chooses a pair of opposite
edges. Any two faces agree about their common side. Check separately
that the selected edges have no common endpoints.
"""
from collections import Counter,defaultdict
import gzip,json
from compare import SOURCE
from collapse import quotient,canonical
from pathlib import Path

WORK=Path("output/z-universal/pentagons")


def choices(faces):
    rows=[]
    around=defaultdict(list)
    for j,(vs,w) in enumerate(faces):
        e=[tuple(sorted((x,vs[(i+1)%len(vs)]))) for i,x in enumerate(vs)]
        for a in e:around[a].append(j)
        if w[0]==4:
            row=[set(e[::2]),set(e[1::2])]
        elif len(w)==4 and w[0]!=w[2]:
            k,=[i for i in range(4) if w[i]==w[(i+1)%4]==3]
            row=[{e[(k+2)%4]}, {e[(k+1)%4],e[(k+3)%4]}]
        else:
            row=[set()]
        rows.append(row)
    # Propagate equality of the selection flags across each side.
    adj=defaultdict(list)
    for e,(f,g) in around.items():
        adj[f].append((g,e))
        adj[g].append((f,e))
    # Synchronous rounds. Each side constraint is equality, negation,
    # or a prescribed bit. Once every choice is fixed, check all pairs.
    rounds=0
    while any(len(r)>1 for r in rows):
        new=[]
        for f,row in enumerate(rows):
            for g,e in adj[f]:
                options={e in r for r in rows[g]}
                row=[r for r in row if (e in r) in options]
                if not row:return 'conflict',None,rounds+1
            new.append(row)
        if new==rows:return 'undecided',None,rounds
        rows=new
        rounds+=1
    for e,(i,j) in around.items():
        if (e in rows[i][0])!=(e in rows[j][0]):
            return 'conflict',None,rounds
    selected=set().union(*(r[0] for r in rows))
    if len({x for e in selected for x in e})!=2*len(selected):return 'incident',None,rounds
    return 'forced_matching',{e:int(e not in selected) for e in around},rounds


def run():
    data=json.loads((WORK/'cores.json').read_text())
    records=json.load(gzip.open(SOURCE))['types']
    stats=defaultdict(Counter)
    seen=defaultdict(Counter)
    sizes=defaultdict(Counter)
    steps=defaultdict(Counter)
    for t in records.values():
        p=t['pentagons']
        if p<9:continue
        fs=t['faces']
        key=str(p)+('R' if any(4 in w for _,w in fs) else '')
        status,a,rounds=choices(fs)
        stats[key][status]+=1
        if p>=11:
            assert a is not None
            steps[key][rounds]+=1
            if key in ("11","12"):assert rounds<=2
            q=quotient(fs,a)
            assert len({x for f,w in q for x in f})==len({x for f,w in fs for x in f})-sum(v==0 for v in a.values())
            seen[key][canonical(q)]+=1
            sizes[key][sum(v==0 for v in a.values())]+=1
    for k,actual in seen.items():
        expected=Counter({canonical(row['faces']):row['selected'] for row in data[k]['quotients'] if row['selected']})
        assert actual==expected
    return dict(choices=stats,matching_sizes=sizes,rounds=steps,
                verified=sum(sum(s.values()) for s in seen.values()))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    print(json.dumps(run(),indent=2,sort_keys=True))

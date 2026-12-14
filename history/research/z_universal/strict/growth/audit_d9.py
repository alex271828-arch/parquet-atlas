"""Measure two timed d=9 searches and compare their discoveries after the fact."""
from audit_mixed import ARCHIVE, archived, rows
from reduce_maps import key, reductions
from certify import HERE, check
from collections import Counter
import json


def collar_audit(folder):
    """Read every rectangle directly from the oriented, closed face cycles."""
    summary = json.loads((folder/'summary.json').read_text())
    sweep = summary['sweeps'][-1]
    unfinished = sweep['deficits']['9']['open_roots']
    words = summary['root_words']
    lookup = {}
    for j, ring in enumerate(words):
        reflected = [w[0] + w[:0:-1] for w in reversed(ring)]
        for order in (ring, reflected):
            for k in range(4):
                check(lookup.setdefault(tuple(order[k:] + order[:k]), j) == j)

    def rectangles(fs):
        turn = {(v[i], v[i-1]): (str(a), v[(i+1) % len(v)])
                for v, w in fs for i, a in enumerate(w)}
        for v, w in fs:
            if w != [4]*4:
                continue
            ring = []
            for i, x in enumerate(v):
                y = start = v[i-1]
                fan = ''
                for _ in range(5):
                    a, y = turn[x, y]
                    fan += a
                    if y == start:
                        break
                check(y == start)
                ring.append(fan)
            yield lookup[tuple(ring)]

    logs = [r.split() for r in (folder/'roots.log').read_text().splitlines()]
    verdicts = rows(folder/'partial-verdicts9.jsonl')
    positive = rows(folder/'partial.jsonl')
    check(len(verdicts) == len(positive))
    by_root = [Counter() for _ in words]
    for i, (row, v) in enumerate(zip(positive, verdicts), 1):
        ids = list(rectangles(row['faces']))
        check(ids[0] == min(ids) and v['line'] == i)
        by_root[ids[0]][v['status']] += 1
    all_strict = Counter(j for r in rows(folder/'partial-types9.jsonl')
                         for j in set(rectangles(r['faces'])))
    adjacent = {j for j, ring in enumerate(words)
                if any(a == b == '43333' for a, b in zip(ring, ring[1:] + ring[:1]))}
    check(set(unfinished) <= adjacent)
    return [dict(root=j, words=words[j], open=j in unfinished,
                 states=int(logs[j][1]), as_least=by_root[j],
                 strict_containing=all_strict[j]) for j in sorted(adjacent)]


def report(folder,terminal):
    summary=json.loads((folder/'summary.json').read_text())
    sweep=summary['sweeps'][-1]
    check(bool(summary.get('terminal_only'))==terminal)
    final=sweep['deficits']['9']
    check(sweep['open_roots']==len(final['open_roots'])==final['open'])
    prefix='partial-' if final['open'] else ''
    name='terminal-' if terminal else ''
    counts=json.loads((folder/f'{prefix}{name}{"summary" if terminal else "geometry"}9.json').read_text())
    inputs=rows(folder / f'{prefix}{name}types9.jsonl')
    new={key(r['faces']):r['faces'] for r in inputs}
    check(len(new)==len(inputs)==counts['terminal_types' if terminal else 'realized'])
    old=archived(ARCHIVE,9)
    classes={k for k,f in new.items() if next(reductions(f),None) is None}
    if terminal:
        check(classes==new.keys())
    matched=set(new)&old.keys()
    result=dict(terminal_only=terminal,workers=sweep['workers'],seconds=sweep['wall_seconds'],
                roots=sweep['roots'],finished=sweep['roots']-final['open'],
                interrupted=sweep['started_roots']-sweep['roots']+final['open'],
                untouched=sweep['roots']-sweep['started_roots'],open=final['open'],
                states=sweep['nodes'],rooted=final['rooted'],angular=final['angular'],
                positive=final['positive'],strict=len(new),terminals=len(classes),
                archived_matches=len(matched),new=len(new)-len(matched),
                archived_full_stratum=len(old))
    print(result)
    return result,new,classes


if __name__=='__main__':
    base=HERE.parents[3]/'output/z-universal/strict'
    a,x,t=report(base/'growth/d9-1800',False)
    b,y,u=report(base/'terminal-growth/charged/d9',True)
    data=dict(full_search=a,terminal_search=b,union=len(x.keys()|y.keys()),terminal_union=len(t|u))
    data['adjacent_43333'] = collar_audit(base/'growth/d9-1800')
    print('union',data['union'],'terminals',data['terminal_union'])
    (base/'terminal-growth/d9-comparison.json').write_text(json.dumps(data,indent=2)+'\n')

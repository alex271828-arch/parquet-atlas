"""Audit the matched-prefix timing experiment and its small full-map control."""
import argparse
import json
from pathlib import Path


def check(folder, label):
    row = json.loads((folder/(label+'.json')).read_text())
    roots = [line.split() for line in (folder/(label+'.roots')).read_text().splitlines()]
    assert row['id'] == label and [int(r[0]) for r in roots] == list(range(row['roots']))
    for field, col in [('nodes',1),('rooted',2),('weighted_nodes',7),('fold_rejects',8)]:
        assert row[field] == sum(int(r[col]) for r in roots)
    assert row['open_roots'] == sum(1-int(r[3]) for r in roots)
    assert row['job_roots'] == sum(int(r[5]).bit_count() for r in roots)
    assert all(bool(int(r[3])) == (not int(r[6])) and not (int(r[6]) & ~int(r[5])) for r in roots)
    if 'subset_visits' in row:
        masks = []
        bits = 0
        for g in row['groups']:
            masks.append(((1 << g['active'])-1) << bits)
            bits += g['active']
        assert row['group_masks'] == masks + [0]*(3-len(masks))
        kinds = [0]*8
        for root in roots:
            index = sum(1<<i for i,m in enumerate(masks) if m & int(root[5]))
            kinds[index] += 1
        assert kinds == row['root_subsets'] and not kinds[0]
        visits = [sum(col) for col in zip(*row['by_vertices_and_subset'])]
        assert visits == row['subset_visits'] and sum(visits) == row['nodes'] and not visits[0]
        assert row['shared_nodes'] == sum(n for i,n in enumerate(visits) if i.bit_count()>1)
        assert row['inventory_visits'] == [sum(n for j,n in enumerate(visits) if j & (1<<i))
                                            for i in range(len(masks))]
        assert sum(row['inventory_visits']) == row['nodes'] + row['extra_visits']
    return row


def matched(folder, depth):
    rows = [check(folder,k+str(depth)) for k in ('x','y','z','all')]
    mixed = rows[-1]
    assert all(r['bins']==r['grid']==128 and r['workers']==32 and not r['timed_out']
               and r['started_roots']==r['roots'] and r['frontier']==depth for r in rows)
    assert all(not any(map(sum,r['by_vertices_and_subset'][depth+1:])) for r in rows)
    assert [r['groups'][0] for r in rows[:3]] == mixed['groups']
    assert sum(r['job_roots'] for r in rows[:3]) == mixed['job_roots']
    def compare(key):
        separate = sum(r[key] for r in rows[:3])
        together = mixed[key]
        return dict(separate=separate, together=together, speedup=separate/together,
                    reduction=1-together/separate)
    by_vertex = []
    for v in range(4,depth+1):
        parts = [r['by_vertices_and_subset'][v] for r in rows]
        by_vertex.append(dict(vertices=v,separate=[sum(x) for x in parts[:3]],
                              together=sum(parts[3]),subsets=parts[3]))
    return dict(frontier=depth, nodes=compare('nodes'), cpu_seconds=compare('cpu_seconds'),
                wall_seconds=compare('wall_seconds'),elapsed=compare('elapsed'),
                shared_fraction=mixed['shared_nodes']/mixed['nodes'],
                all_three_fraction=mixed['subset_visits'][7]/mixed['nodes'],
                by_vertex=by_vertex,rows=rows)


def control(folder):
    result = [check(folder,k) for k in ('a','b','c','abc')]
    def maps(r):
        records = json.loads((folder/(r['id']+'.maps.json')).read_text())
        codes = {m['canonical_code'] for m in records}
        assert len(codes) == len(records) == r['candidate_maps'] and r['sewing_exhausted']
        return codes
    assert set.union(*(maps(r) for r in result[:3])) == maps(result[3])
    return dict(separate=[r['candidate_maps'] for r in result[:3]],
                together=result[3]['candidate_maps'],identical_canonical_codes=True)


def window(base, near):
    w=json.loads((base/'near/window.json').read_text())
    assert w['groups']==[r['groups'][0]['group'] for r in near['rows'][:3]]
    ids=set(range(w['first'],w['last']+1))
    complete=set(ids)
    counts={}
    for label,run in w['runs'].items():
        roots=run['root_results']
        assert run['workers']==32 and not run['frontier']
        assert len(roots)==len(ids) and {r[0] for r in roots}==ids
        assert run['nodes']==sum(r[1] for r in roots)==sum(map(sum,run['by_vertices_and_subset']))
        assert run['open_roots']==sum(1-r[3] for r in roots)
        assert run['closed']==sum(r[2] for r in roots)
        counts[label]={r[0]:r[1] for r in roots if r[3]}
        complete.intersection_update(counts[label])
    baseline=[line.split() for line in (base/'single/p28.roots').read_text().splitlines()]
    assert all(int(baseline[i][1])==n for i,n in counts['x'].items() if int(baseline[i][3]))
    assert w['complete_block']==(complete==ids)
    w['common_completed_roots']=sorted(complete)
    w['nodes_on_common_roots']={name:sum(table[i] for i in complete) for name,table in counts.items()}
    return w


def report(base, depth):
    first = matched(base/'original',depth)
    other = matched(base/'near',depth)
    # The hardest inventory was run twice, once on each machine.
    for k in ('nodes','job_roots','weighted_nodes','fold_rejects','by_vertices_and_subset'):
        assert first['rows'][0][k] == other['rows'][0][k]
    singles = [check(base/'single',k) for k in ('p28','p27','p26')]
    joint = check(base/'single','mixed')
    assert [r['group'] for r in singles] == [g['group'] for g in joint['groups']]
    assert sum(r['job_roots'] for r in singles) == joint['job_roots']
    return dict(notes=[
        'Groups are V,P,T,R,U with U=A+Z. Bit order follows the three groups listed in each joint run.',
        'Visits count entries before local checks. A shared entry still has live histogram jobs from multiple face inventories.',
        'The matched runs count all entries at the frontier without expanding them. The equal-depth runs are not closure counts.',
        'Worker wall and CPU seconds measure growth. Elapsed includes preparation and cache effects.',
        'The full-depth block on -02 uses original root indices 4 to 34. This is a conditional comparison on consecutive roots that finished for the central inventory on -01.',
        'The 240 second runs have no vertex frontier. Unfinished searches are diagnostics, not comparable full tree sizes.'],
        control16=control(base),original_01=first,neighbors_02=other,
        full_depth_block_02=window(base,other),
        unrestricted_depth_01=dict(separate=singles,together=joint))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--frontier',type=int,default=18)
    args=parser.parse_args()
    data=report(args.folder,args.frontier)
    args.output.write_text(json.dumps(data,indent=2)+'\n')
    for name in ('original_01','neighbors_02'):
        print(name,{k:v for k,v in data[name].items() if k not in ('rows','by_vertex')})

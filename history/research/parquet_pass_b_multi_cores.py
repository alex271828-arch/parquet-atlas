"""Distinct maximal ordinary cores of all positive multi-quad and degree-five strata."""
from collections import Counter, defaultdict
from hashlib import sha256
import json

from parquet_sixty_43334_certificate_reader import read_certificate
from parquet_pass_b_multi import ORDER
from parquet_sixty_54344_prior import degrees_at_b
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import DATA, atomic_json, encode_code, fingerprint


def run(on_core=None):
    hashes = {}
    by_degree = defaultdict(set)
    checks = {}
    map_cores = {}
    map_marks = {}
    owned = defaultdict(Counter)
    initial={'33333','43333','33334','33343'}

    def read(path):
        data = path.read_bytes()
        hashes[str(path.relative_to(DATA))] = sha256(data).hexdigest()
        return json.loads(data)

    def direct(degree, source, positive_rows, expected):
        maps = set()
        for uid, raw_code in positive_rows:
            maps.add(uid)
            if uid not in map_cores:
                code = encode_code(raw_code)
                assert fingerprint(code) == uid
                core, count = contract(code)
                map_cores[uid] = fingerprint(core)
                if on_core is not None:on_core(map_cores[uid],core)
                assert count or uid == map_cores[uid]
                if '5' not in degree:
                    faces=expand(CoreTopology(code),set())
                    map_marks[uid]={''.join(map(str,v)) for v in degrees_at_b(faces)}
            by_degree[degree].add(map_cores[uid])
        assert len(maps) == expected, (degree,source,len(maps),expected)
        checks[degree+'/'+source] = dict(types=expected, cores=len({map_cores[uid] for uid in maps}))
        if '5' not in degree:
            earlier=initial|set(ORDER[:ORDER.index(degree)])
            for uid in maps:
                assert degree in map_marks[uid]
                if map_marks[uid].isdisjoint(earlier):
                    owned[degree][map_cores[uid]]+=1
        return maps

    index = read(DATA/'parquet-pass-b-degree-index.json')['patterns']
    def count(degree):
        return index[degree]['distinct_types_with_this_mark']

    def direct_files(paths):
        for p in sorted(paths):
            for r in read_certificate(p)['result']['maps']:
                if r['metric_status']=='realized':
                    yield r['unmarked_map_sha256'], r['unmarked_code']

    def families(degree, path, positive_field='union', count_field='counts', owned_terms=()):
        d = read(path)
        counts = {key: r['counts'].get(positive_field,0) for key,r in d['families'].items()}
        metric = d[count_field]
        expected = metric[positive_field] if isinstance(metric,dict) else metric
        assert sum(counts.values()) == expected, (path,expected,sum(counts.values()))
        positive = {key for key,v in counts.items() if v}
        official = next((d[k] for k in ('distinct_positive_cores','positive_core_families','positive_cores') if k in d),len(positive))
        assert len(positive) == official
        by_degree[degree].update(positive)
        for uid in positive:
            row=d['families'][uid]['counts']
            value=sum(sign*row.get(field,0) for sign,field in owned_terms)
            assert 0<=value<=counts[uid]
            owned[degree][uid]+=value
        checks[str(path.relative_to(DATA))] = dict(types=expected,cores=len(positive))

    for deg in ('43343','33443','33344','43334','43443'):
        base = DATA/f'parquet-sixty-{deg}-completion'
        paths = list(base.glob('belt-*/layer-*.json'))
        expected = count(deg)
        if deg=='43343':
            paths.extend((DATA/'parquet-sixty-43343-deferred').glob('belt-*/layer-*.json'))
        elif deg=='43334':
            paths = [p for p in paths if p.parent.name not in ('belt-13','belt-19')]
            expected = read(base/'belt-13-families'/'other-17-controls.json')['distinct_types']
            for b in (13,19):
                terms=([(1,'union'),(-1,'earlier_B_degree_patterns')] if b==19 else
                       [(1,'union'),(-1,'earlier_degrees'),(-1,'with_19'),(1,'with_19_and_earlier')])
                families(deg,base/f'belt-{b}-families'/'classification.json',count_field='distinct_types',owned_terms=terms)
        elif deg=='43443':
            paths = [p for p in paths if p.parent.name=='belt-1']
            expected = read(base/'belt-1'/'classification.json')['distinct_closed_types']
            assert read(base/'belt-2'/'classification.json')['distinct_closed_types']==0
            families(deg,base/'belt-3'/'families.json',owned_terms=[(1,'union'),(-1,'any_previous_pass')])
            families(deg,base/'belt-4-5-families.json',owned_terms=[(1,'union'),(-1,'union_with_earlier_degrees')])
        direct(deg,'explicit',direct_files(paths),expected)

    for deg in ('44334','43344','43444','44444'):
        p = DATA/f'parquet-sixty-{deg}-completion'/'families.json'
        field='new_to_preceding_passes' if deg in ('44334','43344') else 'new'
        families(deg,p,owned_terms=[(1,field)])
        assert checks[str(p.relative_to(DATA))]['types'] == count(deg)

    for deg in ('34444','44344'):
        p = DATA/f'parquet-sixty-{deg}-completion'/'direct-closures.json'
        d = read(p)
        direct(deg,'direct',((r['unmarked_map_sha256'],r['unmarked_code']) for l in d['layers'] for r in l['maps'] if r['metric_status']=='realized'),count(deg))

    p = DATA/'parquet-sixty-53333-ico'/'families.json'
    families('53333',p,'types',owned_terms=[(1,'types'),(-1,'prior')])
    mixed = read(DATA/'parquet-sixty-53333'/'classification.json')['mixed_realized_maps']
    def mixed_rows():
        for p in sorted((DATA/'parquet-sixty-53333-mixed').glob('layer-*.json')):
            for uid,r in read(p)['closed'].items():
                if uid in mixed:
                    yield uid,r['canonical_darts']
    direct('53333','mixed',mixed_rows(),len(mixed))
    for uid,row in mixed.items():
        if not row['prior'] and not row['also_icosahedral_belt']:
            owned['53333'][map_cores[uid]]+=1
    for deg in ('53344','54334','54344'):
        p = DATA/f'parquet-sixty-{deg}'/'classification.json'
        d = read(p)
        counts = (d['family_sizes'] if deg=='54344' else
                  {key:r['types'] for key,r in d['core_family_sizes'].items()})
        assert all(v>0 for v in counts.values()) and sum(counts.values()) == count(deg)
        assert len(counts)==d['positive_cores']
        by_degree[deg].update(counts)
        if deg!='54344':
            owned[deg].update({key:r.get('new',0) for key,r in d['core_family_sizes'].items()})
        checks[str(p.relative_to(DATA))] = dict(types=sum(counts.values()),cores=len(counts))
    base = DATA/'parquet-sixty-54444'
    families('54444',base/'ico-census.json','types')
    d = read(base/'39-sixth-fixed.json')
    assert d['maps'].keys() == set(d['exclusively_54444'])
    direct('54444','39-sixth',((uid,r['code']) for uid,r in d['maps'].items() if r['metric']['status']=='realized'),len(d['maps']))
    final=read(base/'classification.json')
    assert len(by_degree['54444'])==final['totals']['positive_cores']
    owned['54444'].update(r['core'] for r in final['new_unmarked_types'].values())
    assert set(by_degree)=={k for k in index if ('5' in k or k.count('4')>=2) and count(k)}
    groups={ 'multi_quad':set.union(*(s for k,s in by_degree.items() if '5' not in k)),
             'pentavalent':set.union(*(s for k,s in by_degree.items() if '5' in k))}
    union=set.union(*groups.values())
    references={d:v['owned'] for d,v in read(DATA/'parquet-pass-b-union'/'multi.json')['by_pattern'].items()}
    references.update({'53333':97413,'53344':12562,'54334':13,'54344':0,'54444':634})
    assert all(set(owned[d])<=by_degree[d] for d in by_degree)
    assert {d:sum(owned[d].values()) for d in by_degree}==references,({d:sum(owned[d].values()) for d in by_degree},references)
    total=Counter()
    for v in owned.values():total.update(v)
    assert sum(total.values())==661877
    return dict(per_pattern={d:len(v) for d,v in sorted(by_degree.items())},
                per_group={k:len(v) for k,v in groups.items()},both=len(set.intersection(*groups.values())),
                union=len(union),degree_marks_per_core={uid:sorted(d for d,v in by_degree.items() if uid in v) for uid in sorted(union)},
                owned_types_per_core={uid:total[uid] for uid in sorted(union)},
                source_checks=checks,source_sha256=hashes)

if __name__=='__main__':
    d=run();atomic_json(DATA/'parquet-pass-b-union'/'multi-cores.json',d)
    print(d['per_pattern'],d['per_group'],d['both'],d['union'])

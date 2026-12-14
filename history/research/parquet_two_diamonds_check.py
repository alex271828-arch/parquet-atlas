"""Audit the signed-word parametrization against the CRP census.
Run from CRP with python3.10 research/parquet_two_diamonds_check.py.
This audit uses project modules. parquet_two_diamonds.py is independent.
"""
from collections import Counter, defaultdict
from itertools import product
import csv
from flint import ctx

from parquet_two_diamonds import (catalogue, templates, face_map, template_faces,
    eligible, available, valid, rule, move, relabel, subsets, G)
from parquet_pass_b_saturated_parents import CoreTopology, normalize, fingerprint
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_finite_union import intrinsic
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import DATA
from parquet_wheel_catalogue import entry
from parquet_wheel_explorer_index import permutations


def template(w):
    return map_code([tuple(zip(*f)) for f in template_faces(w)],None)


def check():
    folder = DATA/'parquet-atlas-remainder'
    with open(folder/'ordinary-cores.csv') as stream:
        register = {r['core']:r for r in csv.DictReader(stream) if r['shape']=='3'}
    assert len(register)==156
    names={fingerprint(template(w)):w for w in templates()}
    assert len(names)==11 and set(names)=={r['template'] for r in register.values()}
    for w in [''.join(z) for z in product('0+-',repeat=3)]+['R']:
        assert names[fingerprint(template(w))] in {move(w,g) for g in G}
        assert len(list(permutations(CoreTopology(template(w))))) == sum(move(w,g)==w for g in G)
        for s in subsets(eligible(w)):
            for o in subsets(available(s)):
                for g in G:
                    assert (valid(rule(w,s),o) ==
                        valid(rule(move(w,g),relabel(s,g)),relabel(o,g)))
    print('Checked 27 seam words and the belt, including all symmetry actions.',flush=True)
    exact = set()
    by_core=defaultdict(Counter)
    families={}
    core_uid={}
    for w,s,o in catalogue():
        faces=face_map(w,s,o)
        code=map_code(faces,None)
        assert code not in exact
        exact.add(code)
        parent,n=contract(code)
        assert n==len(o)
        uid=fingerprint(parent)
        assert core_uid.setdefault((w,s),uid)==uid
        assert uid in register
        sector='B' if any(sorted(k)==[3,6,6,6,6] for f,k in faces) else 'Z'
        by_core[uid][sector]+=1
        if uid not in families:
            assert names[register[uid]['template']]==w
            assert fingerprint(normalize(parent)[0])==register[uid]['template']
            t=CoreTopology(parent)
            assert len(t.optional)==len(available(s))
            rec=entry(parent)
            with ctx.workprec(224):
                closed,eqs=intrinsic(t)
                assert all(x in (-1,0,1) for row in eqs for x in row)
            test=rule(w,s)
            kind='free' if test is None else 'hit' if test[1] is None else 'balance'
            assert len(eqs)==int(kind=='balance') and (closed is None)==(kind=='hit')
            assert len(rec['masks'])==int(register[uid]['types'])
            families[uid]=(t,rec,kind)
    assert len(core_uid)==len(families)==len(register)
    print('Full signed-word maps',len(exact),'on',len(families),'cores.',flush=True)
    # An independent upper bound: expand *every* orbit allowed by the
    # necessary intrinsic length tests, starting with the unmarked core.
    # It matches the recorded realized count separately on every core.
    for uid,(t,rec,_) in families.items():
        for sector in ['B','Z']:
            assert by_core[uid][sector]==int(register[uid][sector])
        for mask in rec['masks']:
            opened={v for i,v in enumerate(rec['sites']) if mask >> i & 1}
            exact.remove(map_code(expand(t,opened),None))
    assert not exact
    print('All labelled maps match.',sum(by_core.values(),Counter()))
    print('Core counts',Counter(f[-1] for f in families.values()))
    print('Type counts',Counter(kind for t,r,kind in families.values() for _ in r['masks']))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    check()

"""Assemble and independently validate the canonical cores outside the dodecahedral chapter."""
from collections import Counter
import gzip
import json

from parquet_pass_b_single_q9_cores import write_codes
from parquet_pass_b_tri_dodecahedral import T22, Q25
from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import DATA, encode_code, fingerprint


def main():
    folder = DATA / 'parquet-pass-b-union'
    families = json.loads((folder / 'ordinary-core-union.json').read_bytes())['fibers']
    codes = {}

    def add(pairs):
        for uid, raw in pairs:
            code = encode_code(raw)
            assert fingerprint(code) == uid
            assert codes.setdefault(uid, code) == code

    for name in ('q9-q27-core-codes', 'trivalent-finite-core-codes'):
        with gzip.open(folder / (name + '.json.gz'), 'rb') as compressed:
            add(json.load(compressed).items())
    with gzip.open(folder / 'higher-finite-core-darts.jsonl.gz', 'rb') as compressed:
        add(map(json.loads, compressed))
    assert codes.keys() == families.keys()
    opening_sites = Counter()
    for key, code in codes.items():
        # Recompute canonicalization and maximality even for archived codes.
        assert contract(code) == (code, 0)
        topology = CoreTopology(code)
        opening_sites[len(topology.optional)] += 1
        if not topology.optional:
            assert families[key]['types'] == 1
            marks = {mark.belt for mark in physical_b_layers(expand(topology, set()))}
            assert marks and marks.isdisjoint({T22, Q25})
    destination = folder / 'residual-core-codes.json.gz'
    write_codes(destination, codes)
    print('Verified', len(codes), 'canonical cores, including', opening_sites[0],
          'with no ordinary opening site and no T22/Q25 mark.', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()

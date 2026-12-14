"""Test contact-graph and intrinsic-positivity headings on the full Q27 catalogue."""
from collections import Counter, defaultdict
import json

from parquet_pass_b_multi_structure import contact_components
from parquet_sixty_43334_194_intrinsic import archive_records,archived
from parquet_sixty_43334_folded_q27 import ARCHIVE, core_codes
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import DATA,atomic_json


def run():
    meta = json.loads((ARCHIVE/'classification.json').read_bytes())
    codes = core_codes(meta)
    summaries = defaultdict(Counter)
    classes = defaultdict(dict)
    groups = Counter()
    representatives = {}
    for key,(row,_,_) in archive_records().items():
        maps = row['union'] if 'union' in row else row['fixed']+row['additional']
        if not maps:continue
        topo = CoreTopology(codes[key]); s=tuple(sorted(topo.optional))
        assert list(s)==row['site_vertex_darts']
        record = archived(key)
        if record is None:
            tag='icosahedral circulation'
        else:
            separation = any(a!=b for a,b in record['separator_pairs'])
            hitting = bool(record['positive_clauses'])
            tag = {(False,False):'free intrinsic supports', (True,False):'coupled splits only',
                   (False,True):'mandatory openings only', (True,True):'coupled splits and mandatory openings'}[separation,hitting]
        fs = len(topo.faces)
        components = contact_components(topo)
        sig = (fs,len(s),components)
        groups[fs,len(s)]+=1
        classes[sig][key]=maps
        summaries[tag].update(cores=1,types=maps)
        representatives.setdefault(tag,key)
    assert sum(q['cores'] for q in summaries.values())==2212
    overall=sum(q['types'] for q in summaries.values())
    assert overall==meta['distinct_closed_PP_types']
    example=max(classes,key=lambda k:(max(classes[k].values())-min(classes[k].values()),len(classes[k])))
    counts=classes[example]
    return dict(scope='All positive Q27 ordinary cores. Intrinsic support rules precede admissible normal frames and the physical Q27 marking.',
                catalogue_types=overall,facet_site_bins=len(groups),contact_profile_bins=len(classes),
                intrinsic_classes=dict(sorted(summaries.items())),sample_key_by_class=representatives,
                same_contact_profile=dict(facets=example[0],sites=example[1],contact_components=example[2],cores=len(counts),
                       min_types=min(counts.values()),max_types=max(counts.values()),min_key=min(counts,key=counts.get),max_key=max(counts,key=counts.get)))

if __name__=='__main__':
    result=run();atomic_json(DATA/'parquet-pass-b-union'/'q27-structure.json',result);print(result)

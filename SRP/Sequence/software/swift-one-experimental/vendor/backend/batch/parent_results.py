"""Read completed v226 listings. All search state and writes belong to v227."""
import hashlib
import json
from pathlib import Path

from proper_listing import EQUIVALENCE
from reference import LIST_SCOPE, normalized
from run_pass81 import read_outcome

ORIGINAL = '849412437b63b5c73d7760702db27f4f75132aa446bcc59807631db4e31bd7d5'
INTERIM = '645d33b0f0e4a9fc6573272174757259ca12969a7801232f729b09bba4aa8813'
BINDINGS = {
    (ORIGINAL,'4c5f2314c9abeffe55405663be9a4457c294f348261c8d3f48c8c39546620d7b'),
    (INTERIM,'ab20bacec311df4b10494ba3b5547d7226a93f1ba0157a0eb6622a9c5207444e'),
}


def checked_json(path, checksum):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(f'Parent file checksum mismatch at {path}')
    return json.loads(data)


def parent_outcome(parent, name, candidate, input_digest, catalogue_digest):
    directory = parent/name
    public = directory/'listing-result.json'
    if not public.is_file():
        return None
    listing_bytes = public.read_bytes()
    result = json.loads(listing_bytes)
    if result.get('global_search_complete') is not True:
        return None
    binding = json.loads((parent/'bindings'/f'{name}.json').read_bytes())
    manifest = json.loads((directory/'manifest.json').read_bytes())
    labels, faces = normalized(candidate)
    source = checked_json(parent/'inputs'/f'{name}.json', input_digest)
    normalized_source = checked_json(directory/'input.json', manifest['input_sha256'])
    if binding['candidate_id'] != candidate['candidate_id'] or binding['input_sha256'] != input_digest:
        raise ValueError(f'{name}: v226 binding differs from catalogue input')
    if (binding['solver_identity'], binding['batch_identity']) not in BINDINGS:
        raise ValueError(f'{name}: unknown v226 wrapper binding')
    if source != candidate or normalized_source['faces'] != faces or manifest['original_labels'] != labels:
        raise ValueError(f'{name}: parent face list or vertex labels differ')
    if result['scope'] != LIST_SCOPE or manifest['scope'] != LIST_SCOPE or result['equivalence'] != EQUIVALENCE:
        raise ValueError(f'{name}: parent scope or listing equivalence differs')
    adoption = directory/'import-provenance.json'
    if adoption.exists():
        receipt = json.loads(adoption.read_bytes())
        expected = dict(kind='adopted-completed-result', source_engine_version=manifest['version'],
                        source_manifest=manifest, candidate_id=candidate['candidate_id'],
                        catalogue_sha256=catalogue_digest, listing_sha256=hashlib.sha256(listing_bytes).hexdigest())
        for field, value in expected.items():
            if receipt.get(field) != value:
                raise ValueError(f'{name}: v226 import receipt mismatch in {field}')
    elif manifest['version'] != '2.2.6' or manifest['program_sha256'] not in (ORIGINAL, INTERIM):
        raise ValueError(f'{name}: earlier producer requires a v226 import receipt')
    summary = read_outcome(directory,0,public.name)
    if result['realizations_file'] != 'proper-realizations.json':
        raise ValueError(f'{name}: unknown parent realization file')
    proper = checked_json(directory/result['realizations_file'],result['realizations_sha256'])
    source_file = proper['source_realizations_file']
    if source_file not in ('realizations.json','terminal/realizations.json') or source_file != result['labeled_realizations_file']:
        raise ValueError(f'{name}: unknown parent labeled listing')
    bank = checked_json(directory/source_file,proper['source_sha256'])
    if (proper['count_is_complete'] is not True or bank['count_is_complete'] is not True
            or proper['equivalence'] != EQUIVALENCE or bank['vertex_order'] != labels
            or len(proper['realizations']) != summary['accepted_count']
            or len(bank['realizations']) != result['labeled_metric_count']):
        raise ValueError(f'{name}: inconsistent completed parent listing')
    return dict(summary,reused=True,parent_version='2.2.6',producer_version=manifest['version'],listing_result=str(public),
                realizations_sha256=result['realizations_sha256'],verification=result['verification'])

"""Read a verified Census pass or any published Filter stage in catalogue order."""
from collections import Counter, defaultdict
import re
from hashlib import sha256
import json
from pathlib import Path


# The topology checks and the catalogue receipt format follow the
# project's Forge and Swift input readers. No upstream solver is imported.
def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _unique(pairs):
    obj = dict(pairs)
    _require(len(obj) == len(pairs), 'Repeated JSON field')
    return obj


def decode(data):
    return json.loads(data, object_pairs_hook=_unique)


def orient_faces(faces, pass_number=None):
    """Check a closed spherical map, orient from the first face and preserve labels."""
    _require(isinstance(faces, list) and faces, 'Expected a nonempty list of face cycles')
    edges = defaultdict(list)
    for i, face in enumerate(faces):
        _require(isinstance(face, list) and 3 <= len(face) <= 11,
                 'Every face must have between 3 and 11 sides')
        _require(all(type(v) is int for v in face) and len(set(face)) == len(face),
                 f'Face {i} requires distinct integer vertex labels')
        for a, b in zip(face, face[1:] + face[:1]):
            edges[min(a, b), max(a, b)].append((i, a < b))
    if pass_number is not None:
        _require(max(map(len, faces)) == pass_number, 'Largest face disagrees with pass')

    neighbors = defaultdict(list)
    for incident in edges.values():
        _require(len(incident) == 2, 'Each edge must belong to exactly two faces')
        (i, a), (j, b) = incident
        neighbors[i].append((j, a == b))
        neighbors[j].append((i, a == b))
    flip, stack = {0: False}, [0]
    while stack:
        i = stack.pop()
        for j, opposite in neighbors[i]:
            required = flip[i] ^ opposite
            if j not in flip:
                flip[j] = required
                stack.append(j)
            _require(flip[j] == required, 'Inconsistent face orientations')
    _require(len(flip) == len(faces), 'Disconnected face map')
    oriented = [face[::-1] if flip[i] else face[:] for i, face in enumerate(faces)]

    # At a vertex the oriented face corners must give a single cyclic permutation.
    links = defaultdict(dict)
    for face in oriented:
        for i, v in enumerate(face):
            links[v][face[i-1]] = face[(i+1) % len(face)]
    for v, link in links.items():
        start = a = next(iter(link))
        visited = set()
        while a not in visited:
            visited.add(a)
            a = link[a]
        _require(a == start and len(visited) == len(link) >= 3, f'Invalid link at vertex {v}')
    _require(len(links) - len(edges) + len(oriented) == 2, 'Expected a spherical map')
    return oriented


def read(path):
    return decode(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def record(line, n, namespace, i):
    row = decode(line)
    faces = row['faces']
    oriented = orient_faces(faces, n)
    counts = Counter(map(len, faces))
    vertices = row['vertex_count']
    ident = sha256(repr((-1, tuple(map(tuple, faces)))).encode('ascii')).hexdigest()
    if (row['schema'] != 'srp-closed-candidate-v1' or not faces
            or row['candidate_id'] != ident or min(counts) < 3 or max(counts) != n
            or (n in (8,10) and counts.keys() & {7,9}) or row['face_count'] != len(faces)
            or row['face_counts'] != {str(k):v for k,v in counts.items()}
            or type(vertices) is not int or vertices < 4 or vertices > sum(map(len,faces))
            or row['edge_count'] * 2 != sum(map(len, faces))
            or vertices-row['edge_count']+len(faces) != 2
            or any(type(v) is not int for f in faces for v in f)
            or {v for f in faces for v in f} != set(range(vertices))
            or any(len(set(f)) != len(f) for f in faces)):
        raise ValueError(f'Invalid Census identity, alphabet or shape at row {i}')
    label = namespace + str(i)
    if namespace != f'{n}C' and row.get(namespace) != label:
        raise ValueError(f'Expected {label} in published order')
    return dict(case=label, faces=oriented, ordinal=i, candidate_id=ident,
                raw=line, input_sha256=sha256(line).hexdigest())


def standalone(path, n, stage, first, last):
    if stage or first != 1 or last not in (1, None):
        raise ValueError('A single JSON map has no stage and only one row')
    raw = path.read_bytes()
    obj = decode(raw)
    cycles = obj.get('faces') if isinstance(obj, dict) else obj
    oriented = orient_faces(cycles, n)
    labels = sorted({v for face in oriented for v in face})
    numbering = {v: i for i, v in enumerate(labels)}
    faces = [[numbering[v] for v in face] for face in oriented]
    case = path.stem if re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,95}', path.stem) else 'map'
    ident = sha256(repr((-1, tuple(map(tuple, cycles)))).encode('ascii')).hexdigest()
    index = sha256(raw).hexdigest()
    line = json.dumps(obj, separators=(',', ':'), allow_nan=False).encode()
    row = dict(case=case, ordinal=1, candidate_id=ident, faces=faces, raw=line, input_sha256=index)
    return [row], dict(pass_number=max(map(len, faces)), namespace=case, stage='single',
                       range=[1, 1], count=1, index_id=index, full_pass=False, vertex_labels=labels)


def select(n, source, stage=None, first=1, last=None, check_only=False):
    source = Path(source).expanduser().resolve()
    if source.is_file() and source.suffix.lower() != '.jsonl':
        return standalone(source, n, stage, first, last)
    folder = source.parent if source.is_file() else source
    if n is not None and (folder/f'pass-{n:02d}').is_dir():
        folder = folder/f'pass-{n:02d}'
    summary = read(folder/'summary.json')
    if n is None:
        n = summary['pass_number']
    if type(n) is not int or n not in range(3, 12) or summary['pass_number'] != n:
        raise ValueError('Pass number disagrees with input')
    if 'stages' in summary:
        if source.is_file() and not stage:
            stage = next((s for s in ('F','FE','FDE','PDE') if source.name==f'{n}{s}.jsonl'),None)
        stage = stage or ('FDE' if 'FDE' in summary['stages'] else 'PDE')
        namespace = f'{n}{stage}'
        cat = folder/(namespace+'.jsonl')
        meta = read(folder/(namespace+'.json'))
        if (summary['version'] != '2.0' or {k:v for k,v in meta.items() if k not in ('stage','reasons')} != summary['stages'][stage]
                or meta['stage'] != stage or meta['published'] is not True
                or meta['processed'] != meta['parents']
                or meta['retained'] + meta['excluded'] != meta['processed']
                or (stage in ('FDE', 'PDE') and summary['complete'] is not True)):
            raise ValueError('Filter has not published this stage consistently')
        count, expected = meta['retained'], meta['sha256']
        origin = dict(census_run_id=summary['census_run_id'], filter_run_id=summary['run_id'],
                      stage_sha256=digest(folder/(namespace+'.json')))
    else:
        if stage and stage != 'C':
            raise ValueError('Filter stage requested for a Census input')
        stage, namespace, cat = 'C', f'{n}C', folder/'candidates.jsonl'
        receipt = folder.parent/'receipts'/f'pass-{n:02d}.json'
        proof, run = read(receipt), read(folder.parent/'run.json')
        data = proof['report']
        if (run['version'] != '2.0' or run['run_id'] != proof['run_id'] or n not in run['plan']
                or proof['stage'] != n or data['pass_number'] != n
                or any(data[k] is not True for k in ('enumeration_exhausted','topology','unique_ids'))
                or summary['enumeration_exhausted'] is not True
                or digest(folder/'summary.json') != proof['evidence']['summary.json']
                or summary['catalogue_sha256'] != data['catalogue_sha256']
                or summary['candidates'] != data['candidates']):
            raise ValueError('Invalid Census receipt or run identity')
        count, expected = data['candidates'], data['catalogue_sha256']
        origin = dict(census_run_id=run['run_id'], receipt_sha256=digest(receipt))
    if source.is_file() and source != cat:
        raise ValueError('Requested file disagrees with selected stage')
    if last is None:
        last = count
    if not (1 <= first <= last <= count or (first==1 and last==count==0)):
        raise ValueError('Requested row range outside catalogue')
    selected, seen, h, i = [], set(), sha256(), 0
    with cat.open('rb') as stream:
        for i, raw in enumerate(stream,1):
            h.update(raw)
            if first <= i <= last and (not check_only or stage != 'C'):
                item = record(raw.rstrip(b'\r\n'),n,namespace,i)
                if item['candidate_id'] in seen:
                    raise ValueError(f'Duplicate identity at row {i}')
                seen.add(item['candidate_id'])
                if not check_only:
                    selected.append(item)
    if i != count or h.hexdigest() != expected:
        raise ValueError('Catalogue count or SHA-256 disagrees with published data')
    return selected, dict(pass_number=n, namespace=namespace, stage=stage, range=[first,last],
                          count=count, index_id=expected, full_pass=first==1 and last==count, **origin)

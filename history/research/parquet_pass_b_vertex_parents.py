"""Recover clipped equilateral corners from pass-B ordinary cores and verify their inverse."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import gzip
import json

from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_core_geometry_control import dart_alignment
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import DATA, atomic_json, fingerprint

OUT = DATA / 'parquet-pass-b-union'


def candidates(t, sizes):
    stars = {star[0]: star for star in t.stars}
    good = []
    for i, face in enumerate(t.faces):
        k = len(face)
        if k not in sizes or any(t.label[d] != k for d in face):
            continue
        neighbors = [t.fid[t.twin[d]] for d in face]
        if len(set(neighbors)) != k:
            continue
        for d in face:
            star = stars[t.vid[d]]
            i0 = star.index(d)
            sector = tuple(t.label[s] for s in (star[i0:] + star[:i0])[1:])
            if sector != (6, 6) and not (len(sector) == 3 and sector[0] == sector[2] == 3
                                          and sector[1] in (3, 4, 5)):
                break
        else:
            good.append(i)
    return good


def raw_map(polygons):
    labels, succ, start = [], [], []
    uses = {}
    for ring, word in polygons:
        n = len(ring)
        if n < 3 or len(set(ring)) != n:
            raise ValueError('face degeneracy')
        base = len(labels)
        for i, v in enumerate(ring):
            w = ring[(i+1) % n]
            if (v,w) in uses:
                raise ValueError('repeated oriented edge')
            uses[v,w] = base+i
            labels.append(word[i])
            start.append(v)
            succ.append(base+(i+1) % n)
    opposite = [uses[w,v] for v,w in uses]
    return list(zip(labels,succ,opposite)), start


def remove_caps(t, choice):
    # A retained old corner lives exactly at a site where a restored tip
    # formerly touched a remaining facet. The parent angles there are 6,6.
    selected = set(choice)
    degrees = {s[0]: len(s) for s in t.stars}
    caps = Counter(t.vid[d] for i in selected for d in t.faces[i])
    polygons = []
    tips = {i: -1-i for i in selected}
    rays = {}
    for i, f in enumerate(t.faces):
        if i in selected:
            continue
        ring,word,pins = [],[],[]
        for d in f:
            v = t.vid[d]
            if v not in caps or (caps[v] == 1 and degrees[v] == 4):
                ring.append(v)
                adjacent = t.fid[t.twin[d]] in selected or t.fid[t.twin[t.prev[d]]] in selected
                word.append(6 if v in caps and adjacent else t.label[d])
            neighbor = t.fid[t.twin[d]]
            if neighbor in selected:
                pins.append((len(ring),v,t.vid[t.follow[d]]))
                ring.append(tips[neighbor])
                word.append(3)
        for j,left,right in pins:
            for near,point in ((ring[j-1],left),(ring[(j+1)%len(ring)],right)):
                pair = ring[j],near
                assert rays.setdefault(pair,point)==point
        polygons.append((ring,word))
    raw, starts = raw_map(polygons)
    canon = canonical(*zip(*raw))
    parent = CoreTopology(canon)
    align,_ = dart_alignment(raw,canon)
    vertex_map = {v:parent.vid[align[d]] for d,v in enumerate(starts)}
    selected = set(tips.values())
    contacts = []
    for (p,q), x in rays.items():
        if (q in selected and p < q and rays[q,p] == x) or (q not in selected and x == q):
            contacts.append(sorted((vertex_map[p],vertex_map[q])))
    return canon, dict(tips=sorted(vertex_map[p] for p in selected), contacts=sorted(contacts))


def clipped_faces(parent, recipe):
    t = CoreTopology(parent)
    tips = set(recipe['tips'])
    contacts = set(map(tuple,recipe['contacts']))
    def point(p,q):
        edge = tuple(sorted((p,q)))
        if edge not in contacts:
            return ('cut',p,q)
        if q in tips:
            return ('met',*edge)
        return ('old',q)

    polygons = []
    for f in t.faces:
        expanded = []
        for j,d in enumerate(f):
            p = t.vid[d]
            if p in tips:
                assert t.label[d] == 3
                expanded.extend(((point(p,t.vid[f[j-1]]),6),(point(p,t.vid[f[(j+1)%len(f)]]),6)))
            else:
                expanded.append((('old',p),t.label[d]))
        ring,word = [],[]
        for j,(p,a) in enumerate(expanded):
            if p == expanded[j-1][0]:
                continue
            if p == expanded[(j+1)%len(expanded)][0]:
                assert a == expanded[(j+1)%len(expanded)][1] == 6
                a = 3
            ring.append(p)
            word.append(a)
        polygons.append((ring,word))
    for s in t.stars:
        p = s[0]
        if p in tips:
            k = len(s)
            polygons.append(([point(p,t.vid[t.twin[d]]) for d in s],[k]*k))
    return polygons


def clip(parent, recipe):
    return map_code(clipped_faces(parent, recipe), None)


def simple_pass(code, sizes):
    topology = CoreTopology(code)
    eligible = candidates(topology,sizes)
    # In the 4,5 pass two candidates cannot share a side. The optional
    # triangle pass chooses a canonical maximal edge-independent set.
    chosen = []
    seen = set()
    for i in eligible:
        if i not in seen:
            chosen.append(i)
            seen.update(topology.fid[topology.twin[d]] for d in topology.faces[i])
    if not chosen:
        return code,None
    p, recipe = remove_caps(topology, chosen)
    if clip(p, recipe) != code:
        raise RuntimeError('Inverse clipping failed')
    return p, recipe


def run():
    source = OUT / 'residual-core-codes.json.gz'
    cores = json.load(gzip.open(source, 'rt'))
    ledger = json.loads((OUT/'ordinary-core-union.json').read_bytes())['fibers']
    roots, histories, root_codes = {}, {}, {}
    by_pent, by45 = set(),set()
    store = {}
    transitions = {}
    for i,(uid,raw) in enumerate(cores.items()):
        code = tuple(map(tuple,raw))
        assert fingerprint(code) == uid
        initial = code
        path = []
        for stage, sizes in enumerate(((5,), (4,5), (3,4,5))):
            while True:
                before = fingerprint(code)
                if (before,sizes) in store:
                    code,recipe = store[before,sizes]
                else:
                    p,recipe = simple_pass(code,sizes)
                    store[before,sizes] = p,recipe
                    code = p
                if recipe is None: break
                after = fingerprint(code)
                move = dict(parent=after,**recipe)
                assert transitions.setdefault(before,move)==move
                path.append(before)
            if stage == 0: by_pent.add(fingerprint(code))
            if stage == 1: by45.add(fingerprint(code))
        key = fingerprint(code)
        roots[uid] = key
        root_codes[key] = code
        histories[uid] = len(path)
    counts = Counter(roots.values())
    weights = Counter()
    for key,parent in roots.items(): weights[parent] += ledger[key]['types']
    top_roots = sorted(counts,key=lambda k:-counts[k])
    return dict(source_sha256=sha256(source.read_bytes()).hexdigest(), input_cores=len(cores),types=sum(weights.values()),
                pentagon_parents=len(by_pent),square_and_pentagon_parents=len(by45),all_roots=len(counts),
                roots_by_members=dict(sorted(Counter(counts.values()).items())),
                growth_depths=dict(sorted(Counter(histories.values()).items())),
                roots=[dict(key=k,cores=counts[k],pp_types=weights[k],darts=root_codes[k]) for k in top_roots],
                parent_of=transitions,core_roots=roots)


if __name__ == '__main__':
    result=run()
    atomic_json(OUT/'vertex-parent-families.json',result)
    print({k:v for k,v in result.items() if k not in ('roots','parent_of','core_roots')})
    print([dict(key=r['key'][:12],cores=r['cores'],types=r['pp_types']) for r in result['roots'][:10]])

"""Shared collar and fold menus from the angular alphabet alone.

A budget restricts a palette menu by available neighbor faces and by the
remaining vertex angles. Repropagation inside that restriction recovers all
common-fold and opposite-edge implications for the inventory.
"""
from collections import Counter, defaultdict
import fcntl
from functools import cache, lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic

from collars import WORDS, diagram, hinge_intervals, left, mirror


def transitions(kinds,stars):
    pairs={(w[i],w[i-1]) for kind in kinds for w in [WORDS[kind]] for i in range(len(w))}
    bounds=hinge_intervals()
    same=defaultdict(list);edges=defaultdict(list)
    for s in stars:same[s[0]].append(s)
    for s,t in product(stars,repeat=2):
        if (s[1],t[-1]) in pairs:
            a,b=bounds[left(s)]
            c,d=bounds[t]
            if max(a,c)<=min(b,d):edges[s,t[0]].append(t)
    return same,edges


def angular_rings(kinds,stars):
    same,edges=transitions(kinds,stars)
    for kind in kinds:
        word=WORDS[kind];n=len(word)
        word=min(word[i:]+word[:i] for i in range(n))
        rotations=[i for i in range(n) if word[i:]+word[:i]==word]
        mirrors=[i for i in range(n) if all(word[(i-j)%n]==word[j] for j in range(n))]
        def visit(r):
            i=len(r)
            if i==n:
                if r[0] not in edges[r[-1],word[0]]:return
                if any(r[j:]+r[:j]<r for j in rotations):return
                if any(tuple(mirror(r[(j-k)%n]) for k in range(n))<r for j in mirrors):return
                yield r
                return
            for w in edges[r[-1],word[i]] if r else same[word[0]]:
                if r and ((i in rotations and w<r[0]) or (i in mirrors and mirror(w)<r[0])):continue
                yield from visit(r+(w,))
        for r in visit(()):yield kind,r


def nearby(kind,ring):
    # A different facet meets this facet at exactly one side or one vertex.
    # At the i-th outgoing side the two neighbor angles are w[1], next_w[-1].
    # At corner i only sectors w[2:-1] can give neighbors meeting just there.
    p=int(kind=='P');r=int(kind=='R');u=int(kind in ('A','Z'));tu=int(kind in ('T','A','Z'))
    for i,w in enumerate(ring):
        for angle in (*w[2:-1],max(w[1],ring[(i+1)%len(ring)][-1])):
            if angle==108:p+=1
            elif angle==90:r+=1
            else:
                tu+=1
                u+=angle==120
    return p,r,u,tu


@cache
def source_digest():
    here=Path(__file__).resolve().parent
    manifest=here/'whole_pass_sources.txt'
    files={Path(__file__).resolve(),manifest}
    files.update(here.parents[1]/r for r in manifest.read_text().splitlines())
    h=sha256()
    for path in sorted(files):
        h.update(path.read_bytes())
    return h.hexdigest()


def create(kinds,stars,bins):
    choices=list(angular_rings(kinds,stars))
    rings=sorted([r for _,r in choices],key=lambda r:-len(r))
    domains,_=diagram(rings,bins,sum(len(r)==5 for r in rings))
    index={s:i for i,s in enumerate(stars)}
    return [(kind,[index[s] for s in ring],domains.get(ring)) for kind,ring in choices]


@lru_cache(maxsize=3)
def prepared(kinds,stars,bins,cache_dir):
    if cache_dir is None:
        rows=create(kinds,stars,bins)
    else:
        folder=Path(cache_dir);folder.mkdir(parents=True,exist_ok=True)
        digest=sha256(repr((source_digest(),kinds,stars,bins)).encode()).hexdigest()
        name=folder/(digest+'.json')
        with (folder/(digest+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if name.exists():
                rows=json.loads(name.read_bytes())
            else:
                rows=create(kinds,stars,bins)
                with NamedTemporaryFile('w',dir=folder,delete=False) as f:
                    tmp=Path(f.name)
                    try:json.dump(rows,f,separators=(',',':'))
                    except BaseException:
                        tmp.unlink(missing_ok=True);raise
                tmp.replace(name)
    corners=sorted({a for s in stars for a in s})
    classes=defaultdict(list)
    full={}
    for k,ids,masks in rows:
        ring=tuple(stars[i] for i in ids)
        totals=Counter(a for w in ring for a in w)
        classes[(nearby(k,ring),len(ring),tuple(totals[a] for a in corners))].append(ring)
        if masks:full[ring]=masks
    return full,classes


def filtered_menu(table,bins,deadline=None,collar_limit=None,cache_dir=None):
    """The cached superset is independent of the inventory's numerical counts."""
    kinds=tuple(sorted(table.inventory))
    full,classes=prepared(kinds,table.stars,bins,str(cache_dir) if cache_dir else None)
    p=table.inventory.get('P',0);r=table.inventory.get('R',0)
    u=table.inventory.get('A',0)+table.inventory.get('Z',0)
    available=(p,r,u,u+table.inventory.get('T',0))
    totals=tuple(table.totals[a] for a in table.corners)
    raw=0;selected={}
    for (near,n,inc),rs in classes.items():
        if deadline is not None and monotonic()>=deadline:raise TimeoutError('shared collar menu time limit')
        if any(a>b for a,b in zip(near,available)):continue
        if not table.attainable(table.vertices-n,tuple(a-b for a,b in zip(totals,inc))):continue
        raw+=len(rs)
        for ring in rs:
            if ring in full:selected[ring]=full[ring]
        if collar_limit and len(selected)>collar_limit:raise TimeoutError('shared collar menu row limit')
    if len(selected)==len(full):return raw,selected
    active=sorted(selected,key=lambda r:-len(r))
    final,_=diagram(active,bins,sum(len(r)==5 for r in active),initial=selected)
    return raw,final

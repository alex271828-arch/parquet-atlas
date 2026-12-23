"""Survey two virtual hinge chords with unrestricted seed triangles."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from collars import edge_faces, fans


def mask(labels):
    return sum(1<<v for v in labels)


def labels(s):
    while s:
        x=s&-s
        yield x.bit_length()-1
        s^=x


def add_bars(neighbors,vertices):
    group=mask(vertices)
    for v in vertices:
        neighbors[v]|=group^(1<<v)


def transfers(faces):
    """A complete alternating four-face fan is placed by any adjacent pair."""
    found=[]
    for v in sorted(set().union(*faces)):
        incident=[f for f in faces if v in f]
        if len(incident)!=4:
            continue
        corners={}
        for f in incident:
            j=f.index(v);corners[f[j-1]]=(f[(j+1)%len(f)],f)
        current=min(corners);first=current;order=[]
        for _ in range(4):
            if current not in corners:break
            current,f=corners[current]
            order.append(f)
        if len(order)!=4 or current!=first:continue
        sizes=[len(f) for f in order]
        if sizes[:2]!=sizes[2:] or 2*sum(sizes[:2])==sizes[0]*sizes[1]:
            continue
        full=mask(sorted(set().union(*incident)))
        for j,f in enumerate(order):
            latter=order[(j+1)%4]
            found.append((v,mask(sorted(set(f)|set(latter))),full))
    return found


def enlarge(start,neighbors,panels,contacts,whole_mask,record=False):
    known=start; steps=[]
    while known!=whole_mask:
        old=known
        for i,panel in enumerate(panels):
            if panel&~known and (panel&known).bit_count()>=3:
                if record:steps.append(('panel',i,list(labels(panel&known))[:3]))
                known|=panel
        for v,seed,full in contacts:
            if seed&~known==0 and full&~known:
                if record:steps.append(('contact',v,list(labels(seed))))
                known|=full
        for v in labels(whole_mask&~known):
            anchors=neighbors[v]&known
            if anchors.bit_count()>=3:
                if record:steps.append(('distances',v,list(labels(anchors))))
                known|=1<<v
        if known==old:break
    return known,steps


def survey(faces,core,whole):
    collar=core['fan_faces']+core['full_collar_faces']
    domain=faces if whole else [faces[j] for j in collar]
    vertices=sorted(set().union(*domain))
    fullmask=mask(vertices)
    patch_vertices=sorted(set().union(*(faces[j] for j in collar)))
    patch_mask=mask(patch_vertices)
    panels=[mask(f) for f in domain];contacts=transfers(domain)
    base=[0]*(max(vertices)+1)
    for f in domain:add_bars(base,f)
    possibilities={h:sorted(set(faces[j])|set(faces[k]))
                   for h,rows in edge_faces(faces,collar).items() if len(rows)==2
                   for j,k in [rows]}
    seed_tris=[(t,mask(t)) for t in combinations(patch_vertices,3)]
    best={};counts=Counter(); examples={};worked={};first_steps={}
    # The exterior contact condition at 12 uses vertices 11,12,13,14,26;
    # the corresponding label set for the reflected core follows the automorphism.
    targets={'collar':patch_mask,'whole':fullmask}
    if core['apex']==1:
        targets.update(hub19=mask([5,6,10,11]),gram12=mask([11,12,13,14,26]),
                       both=mask([5,6,10,11,12,13,14,26]))
    attempts=0
    for h1,h2 in combinations(possibilities,2):
        neighbors=base[:]
        add_bars(neighbors,possibilities[h1]);add_bars(neighbors,possibilities[h2])
        for (a,b,c),seed in seed_tris:
            if not ((neighbors[a]>>b)&1 and (neighbors[a]>>c)&1 and (neighbors[b]>>c)&1):
                continue
            attempts+=1
            end,_=enlarge(seed,neighbors,panels,contacts,fullmask)
            for name,target in targets.items():
                score=(end&target).bit_count()
                key=(score,end.bit_count())
                if name not in best or key>best[name]:
                    best[name]=key
                    _,steps=enlarge(seed,neighbors,panels,contacts,fullmask,record=True)
                    examples[name]=dict(seed=[a,b,c],hinges=[h1,h2],reached=list(labels(end)),steps=steps)
                if target&~end==0:
                    counts[name]+=1
                    worked.setdefault(name,Counter())[(h1,h2)]+=1
                    if name=='whole' and (h1,h2) not in first_steps:
                        _,steps=enlarge(seed,neighbors,panels,contacts,fullmask,record=True)
                        first_steps[(h1,h2)]=dict(seed=[a,b,c],steps=steps)
    return dict(apex=core['apex'],scope='whole body' if whole else 'collar',
                hinge_pairs=len(possibilities)*(len(possibilities)-1)//2,
                seed_histories=attempts,
                target_summary={k:dict(required=t.bit_count(),best_reached=best[k][0],
                                       complete_histories=counts[k],successful_hinges=[
                                           dict(hinges=pair,count=count,**(first_steps[pair] if k=='whole' else {}))
                                           for pair,count in sorted(worked.get(k,{}).items())],example=examples[k]) for k,t in targets.items()})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();raw=args.input.read_bytes();faces=json.loads(raw)['faces']
    data=dict(face_sha256=sha256(raw).hexdigest(),scope='Permissive upper bound on trilateration or rigid panel growth; pivots left unverified.',
              cases=[survey(faces,core,whole) for core in fans(faces) if core['apex'] in (1,17) for whole in (False,True)])
    with args.out.open('x') as f:json.dump(data,f,indent=2)

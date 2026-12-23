"""Compile a seven-bar seed strip and extend its panels using the target's own incidences."""
from itertools import combinations, permutations
from pathlib import Path
from collections import defaultdict
import json,sys
from sample import HERE,V14,chart
sys.path.insert(0,str(V14));from planner import topology
sys.path.insert(0,str(V14.parent/'regular-face-structural-v11'));from signs import forbidden_pairs

def pair(a,b):return tuple(sorted((a,b)))

def compile(faces):
    faces,stars,edges=topology(faces)
    strip, slots=chart(faces);real_to_native={v:i for i,v in slots.items()}
    for label in sorted(stars):
        if label not in real_to_native:
            real_to_native[label]=next(i for i in range(64) if i not in real_to_native.values())
    to_native=lambda vs:[real_to_native[v] for v in vs]
    nfaces=[to_native(f) for f in faces];keys={}
    for f in nfaces:
        for i,j in combinations(range(len(f)),2):
            gap=min(j-i,len(f)-(j-i));assert len(f) in (3,5) and gap in (1,2)
            key=pair(f[i],f[j]);assert key not in keys or keys[key]==gap;keys[key]=gap
    known=set(slots)
    nlabels=set(real_to_native.values());steps=[]
    for new,p,q,r in ((18,10,5,25),(28,23,15,34),(19,25,18,31),(22,15,14,28)):
        assert all(keys[pair(new,k)]==1 for k in (p,q,r)) and all(keys[pair(p,k)]==1 for k in (q,r))
    def add(v,op,args):
        steps.append(dict(vertex=v,op=op,args=list(args)));known.add(v)
    while known!=nlabels:
        pick=None
        for f in nfaces:
            if len(f)!=5 or set(f)<=known:continue
            for orient in (f,list(reversed(f))):
                for j in range(5):
                    g=orient[j:]+orient[:j]
                    if set(g[:3])<=known and g[3] not in known:
                        pick=g;break
                if pick:break
            if pick:break
        if pick:
            add(pick[3],'pentagon',pick[:3]);continue
        opts=[]
        for v in nlabels-known:
            nb=[a for a in known if pair(a,v) in keys]
            for p,q,r in permutations(nb,3):
                lengths=[keys[pair(v,x)] for x in [p,q,r]]
                if keys.get(pair(p,q))==keys.get(pair(p,r))==1 and lengths[:2]==[1,1]:
                    if lengths[2]==1 and q>r:continue
                    op='twin' if lengths[2]==1 else 'apex'
                    opts.append((-len(nb),op,v,p,q,r))
        if not opts:break
        _,op,v,p,q,r=min(opts);add(v,op,[p,q,r])
    arcs={(v,f[(j+1)%len(f)]):f for f in nfaces for j,v in enumerate(f)}
    hinges=[];edge_index={}
    for a,b in edges:
        x,y=real_to_native[a],real_to_native[b]
        cs=[v for v in arcs[x,y] if v not in (x,y)];ds=[v for v in arcs[y,x] if v not in (x,y)]
        # Prefer the earliest placed third point on each side.
        rank={k:i for i,k in enumerate([*sorted(slots),*[s['vertex'] for s in steps]])}
        c=min(cs,key=lambda v:rank.get(v,99));d=min(ds,key=lambda v:rank.get(v,99))
        edge_index[pair(a,b)]=len(hinges);hinges.append([x,y,c,d])
    conditions=set()
    for a,fan in stars.items():
        ids=[edge_index[pair(a,b)] for b,_,_ in fan]
        sizes=tuple(len(faces[f]) for _,_,f in fan)
        if sizes in ((3,5,3,5),(5,3,5,3)) or len(fan)==3:conditions.update((k,) for k in ids)
        if len(fan)==5:conditions.update(tuple(sorted(q)) for q in combinations(ids,3))
    for q in forbidden_pairs(faces,stars):conditions.add(tuple(sorted(edge_index[pair(*e)] for e in q)))
    return dict(labels=real_to_native,strip=strip,steps=steps,core=sorted(slots),lengths=[[*e,k] for e,k in keys.items()],
                hinges=hinges,conditions=sorted(conditions),reached=len(known),faces=nfaces)

def header(model):
    def rows(data):return ',\n'.join('{'+','.join(map(str,row))+'}' for row in data)
    ops={'twin':0,'apex':1,'pentagon':2}
    return ('static const int hinge_edges[][4]={'+rows(model['hinges'])+'};\n'
            +'static const int hinge_conditions[][3]={'+rows([list(a)+[-1]*(3-len(a)) for a in model['conditions']])+'};\n'
            +'static const int next_vertices[][5]={'+rows([[ops[o['op']],o['vertex'],*o['args']] for o in model['steps']])+'};\n'
            +'static const int chord_rows[][3]={'+rows(model['lengths'])+'};\n')

if __name__=='__main__':
    fs=json.load(open(V14/'runs/C37/input.json'))['faces'];m=compile(fs)
    (HERE/'model.json').write_text(json.dumps(m,indent=2)+'\n');(HERE/'target.hpp').write_text(header(m))
    print(m['reached'],len(m['steps']),m['steps'][:9])

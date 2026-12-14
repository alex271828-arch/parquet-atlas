"""After-the-fact diagnostics only. Never an input to the searches."""
from collections import Counter,defaultdict
import gzip,json,statistics
from pathlib import Path

SOURCE=Path('output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz')

def can_triangulate(faces):
    # Cone P. Can a choice of a diagonal for each Q give the formal
    # valences at every old vertex? This ignores all metric restrictions.
    remaining=Counter()
    occ=defaultdict(list)
    for v,w in faces:
        for i,x in enumerate(v):
            remaining[x]+=int(w[i]==6)
            if len(v)==4:occ[x].append((tuple(v),i%2))
    if any(remaining[x]>len(occ[x]) for x in remaining):return False
    def extend(choices):
        while True:
            first=None
            more=False
            for x,items in occ.items():
                r=remaining[x]-sum(choices.get(f)==a for f,a in items)
                free=[(f,a) for f,a in items if f not in choices]
                if not 0<=r<=len(free):return False
                if not free:continue
                if r in (0,len(free)):
                    for f,a in free:choices[f]=a if r else 1-a
                    more=True
                elif first is None:first=free[0][0]
            if not more:break
        if first is None:return True
        return any(extend({**choices,first:a}) for a in (0,1))
    return extend({})

def equations(faces):
    sides={}
    eq={}
    def root(e):
        while eq[e]!=e:e=eq[e]
        return e
    def same(x,y):eq[root(x)]=root(y)
    sums=[]
    parts=[]
    for vs,w in faces:
        n=len(vs)
        pairs=[(vs[i],vs[(i+1)%n]) for i in range(n)]
        e=[tuple(sorted(key)) for key in pairs]
        for x in e:eq.setdefault(x,x)
        if n==3:
            kinds='TTT'
            same(e[0],e[1])
            same(e[0],e[2])
        elif n==5:
            kinds='PPPPP'
        elif w[0]==w[2]:
            kinds='AAAA'
            same(e[0],e[2])
            same(e[1],e[3])
        else:
            kinds=''.join({(3,3):'L',(6,6):'S'}.get((w[i],w[(i+1)%4]),'Z') for i in range(4))
            j=kinds.index('L')
            same(e[(j+1)%4],e[(j+3)%4])
            sums.append((e[j],e[(j+2)%4],e[(j+1)%4]))
            e=e[j:]+e[:j]
        for x,k in zip(pairs,kinds):
            assert x not in sides
            sides[x]=k
        parts.append(('Z' if 'L' in kinds else kinds[0],e))
    assert len(sides)==2*len(eq)
    return sides,root,sums,parts


def analyze(faces):
    sides,root,sums,parts=equations(faces)
    contacts=Counter(sides[y,x] for (x,y),k in sides.items() if k=='L')
    assert contacts
    # Lower bounds for the integer triangular-grid construction. Relax
    # long = short + leg to long >= short + leg.
    children=defaultdict(list)
    for a,b,c in sums:children[root(a)].append((root(b),root(c)))
    cache={}
    def length(x):
        if x not in cache:
            cache[x]=max((length(y)+length(z) for y,z in children[x]),default=1)
        return cache[x]
    triangles=0
    for k,e in parts:
        l=[length(root(a)) for a in e]
        if k=='T':triangles+=l[0]**2
        if k=='A':triangles+=2*l[0]*l[1]
        if k=='Z':triangles+=l[1]**2+2*l[1]*l[2]
        if k=='P':triangles+=5+2*sum(a-1 for a in l)
    return dict(vertices=len({x for x,y in sides}),paired_only=set(contacts)=={'L'},
                meets_P=contacts['P']>0,grid_min=2+(triangles+1)//2,
                single_diagonals=can_triangulate(faces))

def report(group):
    grid=[x['grid_min'] for x in group]
    return dict(types=len(group),paired_only=sum(x['paired_only'] for x in group),
                long_base_on_P=sum(x['meets_P'] for x in group),
                single_diagonals=sum(x['single_diagonals'] for x in group),
                grid_vertex_lower_bound=dict(min=min(grid),median=statistics.median(grid),
                   max=max(grid),over_92=sum(k>92 for k in grid),over_120=sum(k>120 for k in grid)))
if __name__=='__main__':
    records=json.load(gzip.open(SOURCE))['types']
    assert len(records)==6202
    result={'source':str(SOURCE),'use':'Diagnostic comparison with saved types only.'}
    for p in (11,12):
        group=[]
        for t in records.values():
            if t['pentagons']!=p:continue
            fs=t['faces']
            if any(4 in w for _,w in fs):continue
            assert sum(len(v)==5 for v,w in fs)==p
            group.append(analyze(fs))
        result[str(p)]={'all':report(group),'V>=40':report([a for a in group if a['vertices']>=40])}
    print(json.dumps(result,indent=2))

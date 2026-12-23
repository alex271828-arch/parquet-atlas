"""Closed interval covers for opposite-ray dots at four-valent vertices.

Both bin counts have independent state. Degree-three and degree-five vertices
still enforce edge equalities and fixed corner angles in the global Gram check.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from . import local_gram as g

def div_positive(x,y):
    quotients=[(u*g.S,v) for u in x for v in y]
    return min(a//b for a,b in quotients),max(-(-a//b) for a,b in quotients)

def indices(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask-=bit

def crossed(a,b,c,d,x,y):
    """Sufficient strict cofactor-sign test; uncertainty always returns False.

    Gram order is the cyclic ray order. Off-diagonals are a,x,d,b,y,c.
    adj(G)[:,0] is a null vector when rank(G)=3. Its signs ++-- or +--+
    force a positive combination in two nonadjacent face sectors.
    """
    if g.det3(b,c,y)[0] <= 0:
        return False
    by, cy, bc = g.mul(b,y), g.mul(c,y), g.mul(b,c)
    b_cy, c_by, bc_y = g.sub(b,cy), g.sub(c,by), g.sub(bc,y)
    c20 = g.add(g.sub(g.mul(a,b_cy),g.mul(x,g.sub(g.ONE,g.square(y)))),g.mul(d,c_by))
    if c20[1] >= 0:
        return False
    c10 = g.sub(g.sub(g.mul(x,b_cy),g.mul(a,g.sub(g.ONE,g.square(c)))),g.mul(d,bc_y))
    c30 = g.sub(g.sub(g.mul(x,c_by),g.mul(a,bc_y)),g.mul(d,g.sub(g.ONE,g.square(b))))
    return (c10[0]>0 and c30[1]<0) or (c10[1]<0 and c30[0]>0)



class FoldCover:
    def __init__(self, bins, node_limit=4096):
        if bins < 2 or bins > 4096 or bins & (bins-1):
            raise ValueError('Fold resolution must be a power of two between 2 and 4096')
        self.bins = bins
        self.node_limit = node_limit
        self.step = 2*g.S//bins
        self.full_mask = (1 << bins)-1
        self.component_cache = {}

    def cells(self, interval):
        lo,hi=interval
        first=max(0,-(-(lo+g.S)//self.step)-1)
        last=min(self.bins-1,(hi+g.S)//self.step)
        return ((1<<(last-first+1))-1)<<first if first<=last else 0

    @lru_cache(None)
    def rows(self, sizes):
        a,b,c,d=(g.cosine(k) for k in sizes)
        product1=g.add(g.mul(a,d),g.mul(b,c))
        product2=g.add(g.mul(a,c),g.mul(b,d))
        result=[]
        for i in range(self.bins):
            x=(-g.S+i*self.step,-g.S+(i+1)*self.step)
            D1,D2=g.det3(a,b,x),g.det3(c,d,x)
            if D1[1]<0 or D2[1]<0:
                result.append(0);continue
            den=g.sub(g.ONE,g.square(x))
            if den[0]<=0:
                result.append(self.full_mask);continue
            centre=g.sub(product1,g.mul(x,product2))
            rad=g.sqrt(g.mul((max(0,D1[0]),D1[1]),(max(0,D2[0]),D2[1])))
            plus=self.cells(div_positive(g.add(centre,rad),den))
            minus=self.cells(div_positive(g.sub(centre,rad),den))
            result.append(plus|minus)
        return tuple(result)

    @lru_cache(None)
    def relation(self, sizes):
        forward=self.rows(sizes)
        inverse=self.rows(sizes[1:]+sizes[:1])
        reverse=[0]*self.bins;result=[]
        for i,m in enumerate(forward):
            bit=1<<i; keep=0
            for j in indices(m):
                if inverse[j]&bit:
                    keep|=1<<j;reverse[j]|=bit
            result.append(keep)
        return tuple(result),tuple(reverse)

    def check(self, faces):
        arcs=defaultdict(dict)
        for f in faces:
            for i,v in enumerate(f):
                arcs[v][f[i-1]]=(f[(i+1)%len(f)],len(f))
        parent={}
        def root(k):
            parent.setdefault(k,k)
            while k!=parent[k]:
                parent[k]=parent[parent[k]];k=parent[k]
            return k
        def local(v,a,b):return (v,min(a,b),max(a,b))
        def merge(x,y):parent[root(x)]=root(y)
        pins=[];stars=[]
        for v,arc in arcs.items():
            rays=[];sizes=[];r=min(arc)
            for _ in arc:
                rays.append(r);r,size=arc[r];sizes.append(size)
            if r!=rays[0] or len(set(rays))!=len(arc):raise ValueError('not one cyclic fan')
            for i,u in enumerate(rays):
                pins.append((local(v,u,rays[(i+1)%len(rays)]),sizes[i]))
                merge(local(v,rays[i-1],rays[(i+1)%len(rays)]),('edge',min(v,u),max(v,u)))
            if len(rays)==4:stars.append((local(v,rays[0],rays[2]),local(v,rays[1],rays[3]),tuple(sizes)))
        domains={}
        for key,n in pins:
            k=root(key);domains[k]=domains.get(k,self.full_mask)&self.cells(g.cosine(n))
        rules=[]
        for x,y,sizes in stars:
            x,y=root(x),root(y)
            domains.setdefault(x,self.full_mask);domains.setdefault(y,self.full_mask)
            table,back=self.embedded_relation(sizes)
            if x==y:
                domains[x]&=sum(1<<i for i,m in enumerate(table) if m&(1<<i))
            else:rules.append((x,y,table,back))
        degree=defaultdict(int)
        for x,y,_,_ in rules:degree[x]+=1;degree[y]+=1
        nodes=0
        def possible(ds):
            nonlocal nodes
            if nodes>=self.node_limit:return None
            nodes+=1
            if any(not v for v in ds.values()):return False
            changed=True
            while changed:
                changed=False
                for x,y,f,b in rules:
                    for a,c,t,back in ((x,y,f,b),(y,x,b,f)):
                        before=ds[a];other=ds[c]
                        if other.bit_count()<before.bit_count():
                            support=0
                            for j in indices(other):
                                support|=back[j]
                                if support&before==before:break
                            after=before&support
                        else:
                            after=sum(1<<i for i in indices(before) if t[i]&other)
                        if not after:return False
                        if after!=before:ds[a]=after;changed=True
            options=[(ds[k].bit_count(),-v,k) for k,v in degree.items() if ds[k].bit_count()>1]
            if not options:return True
            _,_,k=min(options)
            for i in indices(ds[k]):
                child=ds.copy();child[k]=1<<i
                outcome=possible(child)
                if outcome is not False:return outcome
            return False
        components=0;cached_components=0
        all_rules=rules; graph=defaultdict(set)
        for x,y,_,_ in rules:graph[x].add(y);graph[y].add(x)
        unseen=set(graph);groups=[]
        while unseen:
            group={min(unseen)};todo=list(group)
            for v in todo:
                for u in graph[v]-group:group.add(u);todo.append(u)
            unseen-=group;groups.append(group)
        result=True;total_nodes=0
        if any(not d for d in domains.values()):result=False
        else:
            for group in sorted(groups,key=lambda g:(len(g),min(g))):
                components+=1;rules=[r for r in all_rules if r[0] in group]
                degree=Counter(v for r in rules for v in r[:2]);nodes=0
                variables=sorted(group);renumber={v:i for i,v in enumerate(variables)}
                # Table objects are immutable and retained by their relation-provider caches.
                # Equal keys give an explicit order-preserving variable bijection of
                # the exact same finite CSP, including every initial domain.
                signature=(tuple(domains[v] for v in variables),
                           tuple(sorted((renumber[x],renumber[y],id(f),id(b)) for x,y,f,b in rules)))
                if signature in self.component_cache:
                    verdict,nodes=self.component_cache[signature];cached_components+=1
                else:
                    verdict=possible({v:domains[v] for v in group})
                    if len(self.component_cache)>=10000:self.component_cache.clear()
                    self.component_cache[signature]=(verdict,nodes)
                total_nodes+=nodes
                if verdict is False:result=False;break
                if verdict is None:result=None
        nodes=total_nodes

        return dict(excluded=result is False,reason='empty bin CSP' if result is False else
                    'node limit' if result is None else 'consistent bins',
                    nodes=nodes,bins=self.bins,node_budget=self.node_limit,stars=len(stars),components=components,cached_components=cached_components)

    @lru_cache(None)
    def embedded_relation(self, sizes):
        forward, _ = self.relation(sizes)
        a,b,c,d = (g.cosine(n) for n in sizes)
        result=[];reverse=[0]*self.bins
        for i, mask in enumerate(forward):
            x=(-g.S+i*self.step,-g.S+(i+1)*self.step)
            kept=0;bit=1<<i
            for j in indices(mask):
                y=(-g.S+j*self.step,-g.S+(j+1)*self.step)
                if not crossed(a,b,c,d,x,y):
                    kept|=1<<j;reverse[j]|=bit
            result.append(kept)
        return tuple(result),tuple(reverse)


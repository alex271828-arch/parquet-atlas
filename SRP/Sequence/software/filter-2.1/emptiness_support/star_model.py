"""Flanking-ray products shared across an edge, with degree 3--5 constraints."""
def model(allstars, *, edge_variables=False):
    p={};pins=[];rows=[];trip=[]
    def root(e):
        p.setdefault(e,e)
        while p[e]!=e:p[e]=p[p[e]];e=p[e]
        return e
    for v,(r,s) in allstars.items():
        edges=[tuple(sorted((v,u))) for u in r];k=len(s)
        if k==3:
            for j,e in enumerate(edges):pins.append((e,s[(j+1)%3]))
        if k==4:
            p[root(edges[0])]=root(edges[2]);p[root(edges[1])]=root(edges[3])
            rows.append((edges[1],edges[0],tuple(s)))
        if k==5:
            for j in range(5):
                size=tuple(s[(j+i)%5] for i in range(3))
                trip.append((edges[(j+1)%5],edges[(j+2)%5],edges[(j+4)%5],size))
    idx={}
    def id(e):return idx.setdefault(root(e),len(idx))
    pairs=[(id(e),id(f),s) for e,f,s in rows];tern=[(id(e),id(f),id(h),s) for e,f,h,s in trip]
    pin=[(id(e),k) for e,k in pins]
    if edge_variables:
        return {e:id(e) for e in p}, pairs, tern, pin
    return len(idx),pairs,tern,pin


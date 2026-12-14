"""Pass the exact ray candidates to the spherical interval solver."""
import json,sys
for i,line in enumerate(sys.stdin,1):
    l,f,t=zip(*json.loads(line))
    edge={d:j for j,d in enumerate(d for d,b in enumerate(t) if d<b)}
    seen=set()
    fans=[]
    for a in range(len(t)):
        if a in seen:continue
        d=a;w='';r=[]
        while d not in seen:
            seen.add(d)
            r.append(edge[min(d,t[d])])
            d=f[t[d]]
            w+=str(l[d])
        assert d==a
        fans.append((w,*r))
    print(i,len(fans),len(edge))
    for u in fans:print(*u)

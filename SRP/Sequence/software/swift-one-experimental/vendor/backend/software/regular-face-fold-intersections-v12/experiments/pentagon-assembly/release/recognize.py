"""Find embeddings of a labeled polygon patch, retaining cyclic order up to reversal."""
from collections import defaultdict


def matches(template, faces):
    # The template is supplied coherently oriented and connected by shared edges.
    darts={(a,b):i for i,f in template.items() for a,b in zip(f,f[1:]+f[:1])}
    if len(darts)!=sum(map(len,template.values())):
        raise ValueError('Template contains repeated or incoherently oriented edges')
    incidence=defaultdict(list)
    for i,f in enumerate(faces):
        if len(f)<3 or len(set(f))!=len(f):raise ValueError('Non-simple face')
        for a,b in zip(f,f[1:]+f[:1]):
            incidence[frozenset((a,b))].append(i)
    if any(len(ids)!=2 for ids in incidence.values()):raise ValueError('Expected closed sphere input')
    # A rare root-face size reduces equivalent starting flags.
    sizes=[len(f) for f in faces]
    root=min(template,key=lambda i:sizes.count(len(template[i]))*len(template[i]))
    src=template[root]
    for j,target in enumerate(faces):
        if len(src)!=len(target):continue
        for scale in (1,-1):
            for offset in range(len(src)):
                vmap={};reverse={};fmap={};taken=set()
                stack=[(root,j,src[0],src[1],target[offset],target[(offset+scale)%len(src)])]
                okay=True
                while stack and okay:
                    i,k,sa,sb,ta,tb=stack.pop()
                    if i in fmap:
                        okay=fmap[i]==k and vmap[sa]==ta and vmap[sb]==tb
                        continue
                    f,g=template[i],faces[k]
                    if k in taken or len(f)!=len(g) or ta not in g or tb not in g:
                        okay=False;break
                    start=f.index(sa);j0=g.index(ta)
                    direction=1 if g[(j0+1)%len(g)]==tb else -1
                    if g[(j0+direction)%len(g)]!=tb:
                        okay=False;break
                    fmap[i]=k;taken.add(k)
                    for r in range(len(f)):
                        a,b=f[(start+r)%len(f)],f[(start+r+1)%len(f)]
                        u,v=g[(j0+direction*r)%len(g)],g[(j0+direction*(r+1))%len(g)]
                        if (a in vmap and vmap[a]!=u) or (u in reverse and reverse[u]!=a):
                            okay=False;break
                        vmap[a]=u;reverse[u]=a
                        if (b,a) in darts:
                            next_face,=[n for n in incidence[frozenset((u,v))] if n!=k]
                            stack.append((darts[b,a],next_face,b,a,v,u))
                if okay and len(fmap)==len(template):
                    yield dict(vertices=vmap,faces=fmap)

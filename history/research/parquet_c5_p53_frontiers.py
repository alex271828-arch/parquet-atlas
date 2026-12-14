"""Rooted embeddings of the two U21 frontiers in Timofeenko's P5,3 map."""
from collections import Counter
from parquet_c5_anchored import ROOT,OUT,load,save
from parquet_f_cap_witnesses import oriented_faces
from parquet_c5_anchored_five import prep,BELTS
from parquet_c5_anchored_five_growth import seed,valid,pivot
from parquet_c5_open_arcs import transfer
from parquet_rim10_search_topology import Invalid
from parquet_sixty_43343_interval import IntervalSurface
from flint import ctx

def halfedges(faces):
    return {(a,b):(i,k) for i,(r,w) in enumerate(faces)
            for k,(a,b) in enumerate(zip(r,r[1:]+r[:1]))}

class Target:
    def __init__(self,faces):
        self.faces=oriented_faces([(tuple(r),tuple(w)) for r,w in faces])
        self.he=halfedges(self.faces)
        assert len(self.he)==sum(len(r) for r,w in self.faces)
    def embed(self,patch,j,k,d,inj):
        he=halfedges(patch)
        vertex={};facets={}; todo=[(0,0,j,k)]
        while todo:
            f,t,g,s=todo.pop()
            if f in facets:
                if facets[f]!=g or vertex[patch[f][0][t]]!=self.faces[g][0][s]:return
                continue
            if g in facets.values():return
            r,w=patch[f];rr,ww=self.faces[g]
            if len(r)!=len(rr):return
            facets[f]=g
            for i in range(len(r)):
                a=r[(t+i)%len(r)];b=r[(t+i+1)%len(r)]
                h=(s+d*i)%len(rr);z=rr[h];zz=rr[(h+d)%len(rr)]
                if w[(t+i)%len(r)]!=ww[h]:return
                if a in vertex:
                    if vertex[a]!=z:return
                elif inj and z in vertex.values():return
                vertex[a]=z
                if (b,a) in he:
                    ff,tt=he[b,a]
                    if d==1:gg,ss=self.he[zz,z]
                    else:
                        gg,ss=self.he[z,zz]
                        ss=(ss+1)%len(self.faces[gg][0])
                    todo.append((ff,tt,gg,ss))
        assert len(facets)==len(patch)
        return tuple(facets[i] for i in range(len(patch))),tuple(sorted(vertex.items()))
    def maps(self,patch,inj=True):
        result=[]
        for j,(r,w) in enumerate(self.faces):
            if len(r)!=len(patch[0][0]):continue
            for k in range(len(r)):
                for d in (-1,1):
                    e=self.embed(patch,j,k,d,inj)
                    if e is not None:result.append((j,k,d,e))
        return result

def audit():
    key,rec=next((k,v) for k,v in load(OUT/'parquet-c5-conditional.json.gz')['models'].items() if v['table_id']=='p5-3')
    target=Target(rec['faces'])
    root=load(ROOT/'arc-final-21-0.json.gz')
    known=load(BELTS)['groups']['strict_free'][20];ring=tuple(map(tuple,known))
    e=prep(ring);free=sorted(set(range(5))-set(e));assert free==[0]
    result=[]
    for q in root['free']:
        m=target.maps(q)
        result.append(dict(faces=len(q),inventory=Counter(str(min(tuple(w[i:]+w[:i]) for i in range(len(w)))) for r,w in q),
            embeddings=len(m),orientations=Counter(d for j,k,d,_ in m),root_pentagons=sorted({j for j,k,d,_ in m}),
            example=dict(root_face=m[0][0],offset=m[0][1],orientation=m[0][2],face_map=m[0][3][0],vertex_map=m[0][3][1]) if m else None))
    print('frontier matches',[(r['faces'],r['embeddings'],r['orientations']) for r in result],flush=True)
    save(OUT/'parquet-c5-p53-frontiers.json.gz',dict(type=key,ring=ring,free_edge=free[0],frontiers=result))
    return target,ring,e,root

def trace():
    target,ring,e,record=audit()
    t=Counter();ends=[]; stack=[(seed(),[])]
    while stack:
        fs,hist=stack.pop()
        pairs=[(f.ring,f.word) for f in fs]
        em=target.maps(pairs,False)
        if not em:continue
        t['matching nodes']+=1
        try:s=IntervalSurface(fs)
        except Invalid:t['invalid']+=1;continue
        if not valid(s,ring):t['other star']+=1;continue
        tag=transfer(s,ring)
        if tag:t[tag]+=1;continue
        plan=pivot(s,ring,e)
        if plan is None:
            t['free']+=1
            ed=[(a,b,s.starts[a,b].labels,s.ends[a,b].labels) for a,b in s.starts]
            ends.append(dict(steps=hist,free_boundary=ed,embeddings=len(em)))
            continue
        edge,opts=plan
        if not opts:t['empty']+=1
        seen=0
        for o in opts:
            child=s.advance(edge,o)
            nextpairs=[(f.ring,f.word) for f in child]
            if not target.maps(nextpairs,False):continue
            seen+=1;stack.append((child,hist+[dict(edge=edge,word=o[1],faces=len(child))]))
        if not seen:t['no candidate embeds']+=1
    data=load(OUT/'parquet-c5-p53-frontiers.json.gz')
    data.update(trace_counts=t,target_frontiers=ends)
    save(OUT/'parquet-c5-p53-frontiers.json.gz',data)
    print(t,[(len(z['steps']),len(z['free_boundary'])) for z in ends],flush=True)

if __name__=='__main__':
    with ctx.workprec(192):trace()

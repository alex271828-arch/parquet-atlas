"""Replay the U21 control with its full exact metric and restore its missing fold."""
from parquet_hp_outer import ball
from zipfile import ZipFile
from flint import ctx
from parquet_c5_p53_frontiers import Target,OUT,load,save,seed,valid,pivot,prep,BELTS,transfer,IntervalSurface
from parquet_c5_witnesses import code
from parquet_f_cap_witnesses import sub
from parquet_mixed_chains import REAL,trig
from parquet_layer_links import dot,cross,fold_id,fold_cosine
from parquet_rim8_frames import unit,neg
from parquet_rim10_search_topology import fold
from parquet_rim10_realization import exact_expression
from parquet_sixty_single_quad_lazy import candidate

def geometry(fs):
    zero=REAL(0);one=REAL(1);p=(one+REAL(5).sqrt())/2
    s=trig(5,True)[1]
    a=one/(2*(1-p*p/4).sqrt())
    h=(1-2*p*p*(1-s)).sqrt()
    pool=[zero,a/(2*p),a/2,one/2,a*p/2,p/2,a,s,a*p*p/2,p*p/2,a*p,p*s,p,2*s]
    pool += [-x for x in pool[1:]]
    def closest(x):
        choices=[z for z in pool if abs(float(ball(z))-x)<1e-8]
        v,=choices
        return v
    with ZipFile(OUT.parent/'tmp'/'parquet-c5-conditional-edges.zip') as zipf:
        rows=zipf.read('polyhedra-data/p5-3.off').decode().splitlines()
    xyz=[]
    for line in rows[2:44]:
        x,y,z=map(float,line.split())
        yy=closest(y+float(ball(h)))-h if y<-.7 else closest(y)
        xyz.append((closest(x),yy,closest(z)))
    normals=[]
    for r,w in fs:
        origin=xyz[r[0]]
        n=unit(cross(sub(xyz[r[1]],origin),sub(xyz[r[2]],origin)))
        signs=[]
        for i,v in enumerate(xyz):
            val=dot(sub(v,origin),n)
            if i in r:assert val==0
            else:signs.append(REAL.cmp(val,zero))
        assert len(set(signs))==1 and signs[0]!=0
        normals.append(neg(n) if signs[0]>0 else n)
        for i,v in enumerate(r):
            prev=sub(xyz[r[i-1]],xyz[v]);nxt=sub(xyz[r[(i+1)%len(r)]],xyz[v])
            assert dot(nxt,nxt)==one and dot(prev,nxt)==trig(w[i],True)[0]
    return normals

def run():
    key,rec=next((k,v) for k,v in load(OUT/'parquet-c5-conditional.json.gz')['models'].items() if v['table_id']=='p5-3')
    t=Target(rec['faces']);n=geometry(t.faces)
    r=tuple(map(tuple,load(BELTS)['groups']['strict_free'][20]))
    e=prep(r)
    fs=seed();steps=[];free=[]
    while True:
        s=IntervalSurface(fs);assert valid(s,r) and transfer(s,r) is None
        u,vs=t.embed([(f.ring,f.word) for f in fs],0,0,1,False)
        vv=dict(vs)
        for (a,b),(f,di) in s.halfedges.items():
            if (b,a) in s.halfedges:
                g=s.halfedges[b,a][0]
                assert fold_cosine(fold(fs[f].normal,fs[g].normal))==-dot(n[u[f]],n[u[g]])
        if not s.starts:break
        p=pivot(s,r,e)
        edge=p[0] if p else min(s.starts)
        a,b=edge;f=s.halfedges[edge][0]
        g,offset=t.he[vv[b],vv[a]]
        targetfold=-dot(n[u[f]],n[g]);ww=t.faces[g][1];word=ww[offset:]+ww[:offset]
        if p:
            opts=[c for c in p[1] if c[1]==word and fold_cosine(fold(fs[f].normal,c[0]))==targetfold]
            c,=opts
        else:
            free.append(dict(faces=len(fs),edge=edge,source_edge=(vv[a],vv[b]),word=word,
                         dihedral_cosine=exact_expression(targetfold),decimal=float(ball(targetfold)),frontier=len(s.starts)))
            c=candidate(s,edge,fold_id(targetfold),word)
            assert c is not None
        steps.append((len(fs),edge,u[f],g,word))
        fs=s.advance(edge,c)
        assert len(steps)<150
    assert len(fs)==50 and code([(f.ring,f.word) for f in fs])==key
    res=dict(type=key,rooted_seed_vertices=list(t.faces[0][0]),unit_vertices=42,verified_support_planes=50,
             steps=steps,external_fold_supplied=free,final_map_verified=True)
    save(OUT/'parquet-c5-p53-exact-replay.json.gz',res)
    print(len(steps),free,flush=True)
if __name__=='__main__':
    with ctx.workprec(192):run()

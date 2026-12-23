"""Build a spatial distance closure from two alternating contact stars and a bridge of bars."""
import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
V12=HERE.parents[1]
sys.path.insert(0,str(V12/'planner'))
from plan import PairFolds,alternating,export,gradients,modulus,normalized,topology
sys.path.insert(0,str(V12/'cover'))
from search import search


def key(a,b):return tuple(sorted((a,b)))


class Bridge(PairFolds):
    def __init__(self,faces,stars,seed):
        super().__init__(faces,seed)
        self.faces=faces
        self.stars=stars
        self.processed=[]
        self.pos={}
        self.normals={}

    def norm_face(self,face_id):
        f=self.faces[face_id]
        a,b,c=(self.pos[v] for v in f[:3])
        # The oriented unit normal is the cross product of consecutive unit edges divided by sin(sector).
        s=self.angles[len(f)][1]
        return self.scale(self.div(self.c.one,s),self.cross(self.minus(b,a),self.minus(c,b)))

    def place_face(self,fi,a,b,n):
        f=self.faces[fi]
        i=f.index(a)
        if f[(i+1)%len(f)]!=b:raise ArithmeticError('oriented edge mismatch')
        self.normals[fi]=n
        d=self.minus(self.pos[b],self.pos[a])
        current=self.pos[b]
        alpha=self.angles[len(f)]
        for j in range(2,len(f)):
            d=self.rotate(n,d,(self.sub(self.c.zero,alpha[0]),alpha[1]))
            current=self.plus(current,d)
            self.pos.setdefault(f[(i+j)%len(f)],current)

    def cross_face(self,fi,fj,a,b):
        # fi traverses a->b. fj traverses b->a.
        directed=self.faces[fi]
        if directed[(directed.index(a)+1)%len(directed)]!=b:a,b=b,a
        axis=self.minus(self.pos[b],self.pos[a])
        co,sn=self.known[key(a,b)]
        n=self.rotate(axis,self.normals[fi],(co,self.sub(self.c.zero,sn)))
        self.place_face(fj,b,a,n)

    def regular_contact(self,v):
        if not alternating(self.faces,self.stars[v]):raise ValueError('Contact must be an exposed spherical isogram')
        self.contact(self.faces,v,self.stars[v])
        ids={i for _,_,i in self.stars[v]}
        done=ids&self.normals.keys()
        while done<ids:
            options=[]
            for i in done:
                for j in ids-done:
                    common=set(self.faces[i])&set(self.faces[j])
                    if len(common)==2:
                        a,b=sorted(common)
                        options.append((int(i not in self.anchor_faces),i,j,a,b))
            if not options:raise ArithmeticError('Disconnected contact')
            _,i,j,a,b=min(options)
            self.cross_face(i,j,a,b)
            done.add(j)

    def length(self,a,b):
        for f in self.faces:
            if a in f and b in f:
                j=(f.index(b)-f.index(a))%len(f)
                j=min(j,len(f)-j)
                if j==1:return self.c.one
                if j==2:return self.mul(self.c.two,self.sub(self.c.one,self.angles[len(f)][0]))
        raise ValueError(f'Unknown chord {a,b}')

    def tri(self,target,centers):
        # h is the signed scalar triple product of the three difference vectors.
        a,b,c=(self.pos[n] for n in centers)
        e=self.minus(b,a);f=self.minus(c,a)
        def squared(i,j):
            try:return self.length(centers[i],centers[j])
            except ValueError:
                t=self.minus(self.pos[centers[i]],self.pos[centers[j]])
                return self.dot(t,t)
        aa,bb,cc=squared(0,1),squared(0,2),squared(1,2)
        ab=self.div(self.sub(self.add(aa,bb),cc),self.c.two)
        A,B,C=[self.length(target,n) for n in centers]
        m=self.div(self.add(self.sub(A,B),aa),self.c.two)
        n=self.div(self.add(self.sub(A,C),bb),self.c.two)
        g=self.sub(self.mul(aa,bb),self.mul(ab,ab))
        self.c.positive(g)
        r=self.sub(self.mul(bb,m),self.mul(ab,n))
        s=self.sub(self.mul(aa,n),self.mul(ab,m))
        rad=self.sub(self.sub(self.mul(A,g),self.mul(m,r)),self.mul(n,s))
        name=f'height{target}'
        h=self.c.var(name);self.c.eq(self.mul(h,h),rad)
        self.lift_inputs.append(dict(vertex=target,name=name,centers=centers))
        self.pos[target]=self.plus(a,self.scale(self.div(self.c.one,g),self.plus(
            self.plus(self.scale(r,e),self.scale(s,f)),self.scale(h,self.cross(e,f)))))
        self.processed.append((target,3))

    def closure(self,a,b):
        d=self.minus(self.pos[a],self.pos[b])
        return self.dot(d,d),self.length(a,b)


def find_bridge(faces):
    # Map the identified contact bridge into any input. Original vertex labels
    # label roles in the template only; they impose no restriction on input IDs.
    sys.path.insert(0,str(V12.parent/'regular-face-structural-v11/c35-29-39/cover'))
    from recognize import matches
    template={int(i):f for i,f in json.loads((HERE/'bridge_template.json').read_text()).items()}
    hits=list(matches(template,faces))
    if not hits:raise ValueError('No copy of the two-contact bridge in these faces')
    m=min(hits,key=lambda r:(sum(k!=v for k,v in r['vertices'].items()), sorted(r['vertices'].items())))
    vm,fm=m['vertices'],m['faces']
    v=vm.__getitem__;fi=fm.__getitem__
    g=faces[fi(7)];reverse=g[(g.index(v(2))+1)%len(g)]!=v(4)
    if reverse:faces=[list(reversed(row)) for row in faces]
    for i,row in template.items():faces[fi(i)]=[v(j) for j in row]
    return faces,v,fi,len(hits)


def compile_model(cycles):
    faces,labels=normalized(cycles)
    faces,_,_=topology(faces)
    faces,v,fi,matches_found=find_bridge(faces)
    faces,stars,edges=topology(faces)
    seed=[key(v(2),v(8)),key(v(2),v(4))]
    m=Bridge(faces,stars,seed)
    c=m.c
    m.anchor_faces={fi(7)}
    m.pos[v(2)]=(c.zero,c.zero,c.zero)
    m.pos[v(4)]=m.x
    m.place_face(fi(7),v(2),v(4),m.z)
    m.regular_contact(v(8))
    m.cross_face(fi(7),fi(2),v(2),v(4))
    for role,neighbors in [(0,[2,1,5]),(7,[1,4,14]),(3,[0,1,7]),(6,[0,3,5]),(11,[3,6,7])]:
        m.tri(v(role),[v(z) for z in neighbors])
    # At 11 the known triple 7,3,11 is consecutive in the pentagon, as is 3,6,11 in its triangle.
    for i in (fi(10),fi(11)):
        n=m.norm_face(i)
        a,b,*_=faces[i]
        m.place_face(i,a,b,n)
    first,other=fi(10),fi(11)
    assert faces[first][(faces[first].index(v(11))+1)%len(faces[first])]==v(3)
    axis=m.minus(m.pos[v(3)],m.pos[v(11)])
    n0,n1=m.normals[first],m.normals[other]
    co=m.dot(n0,n1);sn=m.sub(c.zero,m.dot(axis,m.cross(n0,n1)))
    m.known[key(v(3),v(11))]=co,sn
    m.anchor_faces={fi(10),fi(11)}
    m.regular_contact(v(11))
    arms=[(v(a),v(b)) for a,b in [(5,18),(10,18),(14,13)]]
    candidates=[(k+max(stars)+1,*m.closure(*e)) for k,e in enumerate(arms)]
    m.processed.extend((k,0) for k,_,_ in candidates)
    meta=dict(schema='fold-pair-v1',applicable=True,labels=labels,seed_edges=seed,
              faces_sha256=sha256(json.dumps(cycles,separators=(',',':')).encode()).hexdigest(),
              positive_seeds=False,seed_forced_convex=[True,False],height_count=len(m.lift_inputs),
              sheet_count=2**len(m.lift_inputs),construction='spatial contact bridge 8 to 11',
              placement=list(m.pos),closing_bars=arms,template_matches=matches_found,contact_vertices=[v(8),v(11)])
    return m,candidates,meta


def run(args):
    inp=json.loads(args.input.read_text())
    model,rows,meta=compile_model(inp['faces'])
    p=modulus(model.faces)
    point=(2,3)
    d=gradients(model,rows,p,point)
    print('gradients',d,flush=True)
    meta['norm_gradients']=d
    meta['prime']=p;meta['seed_point']=point
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    results=[]
    for i,j in combinations(range(3),2):
        det=(d[i][0]*d[j][1]-d[j][0]*d[i][1])%p
        model.compatibility=[rows[k] for k in (i,j)]
        pair=export(model,dict(meta,closures=[meta['closing_bars'][k] for k in (i,j)],
                     algebraic_independence=dict(proved=bool(det),norm_jacobian_mod_prime=det)))
        label=f'{i}{j}'
        (out/f'pair-{label}.json').write_text(json.dumps(pair)+'\n')
        row=dict(indices=[i,j],determinant=det,nodes=len(pair['nodes']))
        if args.cells:
            res=search(pair,out/f'cover-{label}',depth=args.depth,seconds=args.seconds,max_cells=args.cells)
            row.update(visited=res['totals']['visited'],roots=res['root_enclosures'],
                       pending=res['pending_cells'],coverage=res['pending_compact_coverage'],seconds=res['search_wall_seconds'])
        results.append(row);print(row,flush=True)
        (out/'summary.json').write_text(json.dumps(dict(meta,results=results),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,default=V12/'experiments/mixed-scope-C39/input.json')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--cells',type=int,default=4096)
    parser.add_argument('--depth',type=int,default=20)
    parser.add_argument('--seconds',type=float,default=0)
    run(parser.parse_args())

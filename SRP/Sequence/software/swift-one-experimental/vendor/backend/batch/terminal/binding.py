"""Bind an exact whole-body pose, with its own vertex labels, to compact folds and lift signs."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT),str(ROOT/'disk')]
from uniqueness import Recorder,register,ctx
from compile import api
from reference import normalized,save
from trivalent_metric import A,sub,add,scale,dot,cross,norm,sine,cosine,chord,panel,anchored_face,sphere_vertex


def digest(path):return sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_bytes())
def require(ok,why):
    if not ok:raise ValueError(why)
def cycle(f):
    return min(tuple(f[i:]+f[:i]) for f in (f,f[::-1]) for i in range(len(f)))


class CompiledBindings:
    def __init__(self,chart,uniqueness,input_path):
        chart=Path(chart)
        u=read(uniqueness); ledger=read(chart/'run.json'); ch=read(chart/'chart-indices.json')
        plan=read(chart/'plan.json')
        require(u['input_sha256']==ch['input_sha256']==ledger['faces_sha256']==digest(input_path),
                'Input mismatch')
        require(u['plan_sha256']==ledger['plan_sha256']==digest(chart/'plan.json') and
                u['ledger_sha256']==digest(chart/'run.json') and
                u['frontier_sha256']==ledger['frontier_sha256']==digest(chart/ledger['frontier']),
                'Uniqueness/frontier mismatch')
        require(u['program_sha256']==digest(Path(__file__).with_name('uniqueness.py')),
                'Uniqueness source mismatch')
        self.labels,self.actual=normalized(read(input_path))
        by_label={v:i for i,v in enumerate(self.labels)}
        self.ids=[by_label[v] for v in ch['canonical_to_input_vertex']]
        labs,self.faces,_=api.normalize(plan['whole_body_faces'])
        require(labs==list(range(len(self.ids))) and set(self.ids)==set().union(*self.actual) and
                len(set(self.ids))==len(self.ids),'Invalid vertex permutation')
        face_ids=ch['canonical_to_input_face']
        require(sorted(face_ids)==list(range(len(self.actual))) and len(face_ids)==len(self.faces)
                and all(cycle([self.ids[k] for k in f])==cycle(self.actual[i])
                        for i,f in zip(face_ids,self.faces)),'Invalid face permutation')
        rec=Recorder()
        with ctx.workprec(u['precision_bits']):register(rec,plan,tracked=0)
        self.moves=rec.moves;self.cells=u.get('hulls',u['cells'])
        self.hashes={k:v for k,v in u.items() if k.endswith('sha256')}
        self.hashes.update(uniqueness_sha256=digest(uniqueness),mapping_sha256=digest(chart/'chart-indices.json'))
        require(u['tracked_lifts']==rec.tracked==0,'Unsupported lift-mask encoding')
        # The actual cyclic polygons, with register()'s local-to-normalized label order.
        self.folds=[]
        patch=[[labs.index(plan['disk_to_input_labels'][v]) for v in face] for face in plan['disk_faces']]
        for s in plan['schedule']['witness']['steps']:
            if s['op']=='fold':self.folds.append((patch[s['from_face']],patch[s['to_face']]))
        self.chords={}
        for f in self.faces:
            for (i,a),(j,b) in combinations(enumerate(f),2):
                pair=tuple(sorted((a,b)));target=chord(len(f),j-i)
                if pair in self.chords:require(self.chords[pair]==target,'Inconsistent actual face chords')
                self.chords[pair]=target

    def _matches(self,points):
        require(set(points)==set(self.ids),'Incomplete labeled points')
        raw={i:points[v] for i,v in enumerate(self.ids)}
        root=[row[0] for row in self.moves[0][2]];n=len(root)
        require(self.moves[0][0][0]==0 and n>=3,'Invalid base move')
        a,b,c=(raw[v] for v in root[:3]);x=sub(b,a);z=scale(cross(x,sub(c,b)),1/sine(2,n));y=cross(z,x)
        require(all(norm(e)==1 for e in (x,y,z)) and dot(x,y)==0 and dot(y,z)==0 and dot(z,x)==0,
                'Invalid exact base frame')
        P={v:tuple(dot(sub(p,a),e) for e in (x,y,z)) for v,p in raw.items()}
        angles={};word={};bound_count=0;reached=set()
        for spec,k,rows,bars in self.moves:
            kind,a,b,c,v,h,i,j,l=spec
            if kind==0:
                for label,(x,y) in zip(root,panel(n)):require(P[label]==(x,y,A()),'Base mismatch')
                reached.update(root)
            elif kind==1:
                parent,child=self.folds[h]; E=sub(P[b],P[a])
                N=scale(cross(sub(P[j],P[i]),sub(P[l],P[j])),1/sine(2,len(parent)))
                aa,bb,cc=(P[k] for k in child[:3])
                M=scale(cross(sub(bb,aa),sub(cc,bb)),1/sine(2,len(child)))
                co=dot(N,M);si=-dot(cross(E,N),M)
                require(norm(E)==norm(N)==norm(M)==1 and co*co+si*si==1,'Invalid fold axes')
                require(add(scale(N,co),scale(cross(E,N),-si))==M,'Fold formula mismatch')
                q=child.index(b);cycle=child[q:]+child[:q]
                require(cycle[1]==a,'Invalid oriented fold edge')
                Y=cross(M,scale(E,-1))
                for label,(u,w) in zip(cycle,panel(len(child))):
                    qxyz=add(P[b],add(scale(E,-u),scale(Y,w)))
                    require(qxyz==P[label],'Hinge reconstruction mismatch')
                angles[h]=(co,si);reached.update(child)
            elif kind in (2,3):
                if kind==3:
                    require({a,b,c,v}<=reached,'Contact applied before rays')
                    def corner(x,y):
                        face,=[f for f in self.faces if v in f and
                               {f[f.index(v)-1],f[(f.index(v)+1)%len(f)]}=={x,y}]
                        return -cosine(2,len(face))
                    u=sub(P[a],P[v]);w=sub(P[c],P[v]);den=2+2*dot(u,w)
                    require(norm(u)==norm(w)==1 and den.sign()>0,'Degenerate contact rays')
                    alpha=2*(corner(a,b)+corner(b,c))
                    candidate=add(P[v],sub(scale(add(u,w),alpha/den),sub(P[b],P[v])))
                    require(candidate==P[i] and (i in reached)==bool(h),'Contact reconstruction mismatch')
                    reached.add(i)
                for v,a,b,c,_,_ in rows:
                    require({a,b,c}<=reached,'Panel applied before anchors')
                    face=next((f for f in self.faces if {a,b,c,v}<=set(f)),None)
                    require(face is not None,'No actual affine panel')
                    placed=anchored_face(face,[a,b,c],P)
                    require(placed[v]==P[v],'Affine reconstruction mismatch')
                    reached.add(v)
            elif kind==4:
                require({a,b,c}<=reached,'Lift applied before anchors')
                normal=cross(sub(P[b],P[a]),sub(P[c],P[a]))
                require(norm(normal).sign()>0 and h not in word,'Collinear or repeated lift')
                s=dot(normal,sub(P[v],P[a])).sign()
                for possible in ((s,) if s else (-1,1)):
                    placed=sphere_vertex(self.faces,{k:p for k,p in P.items() if k!=v},
                                         dict(vertex=v,anchors=[a,b,c]),possible)
                    require(placed[v]==P[v],'Sphere reconstruction mismatch')
                word[h]=s; reached.add(v)
            else:raise ValueError(f'Unsupported target-chart move {kind}')
            for a,b,_ in bars:
                require(norm(sub(P[a],P[b]))==self.chords[tuple(sorted((a,b)))],'Closing residual differs from zero')
                bound_count+=1
        require(set(angles)=={0,1} and reached==set(P),'Chart does not reach full body')
        require(set(word)==set(range(len(word))),'Non-contiguous sphere IDs')
        signs=[word[i] for i in range(len(word))]
        words=[list(w) for w in product(*[(s,) if s else (-1,1) for s in signs])]
        matches=[]
        for cell in self.cells:
            ts=[];values=[]
            uppers=cell.get('upper_indices',cell['indices'])
            for axis,(index,chart) in enumerate(zip(cell['indices'],cell['chart'])):
                co,si=angles[axis];den=1+(co if chart==0 else -co)
                if not den:break
                t=si/den
                low=A(Fraction(2*index,1<<cell['depth'])-1)
                high=A(Fraction(2*(uppers[axis]+1),1<<cell['depth'])-1)
                lo_sign,hi_sign=(t-low).sign(),(high-t).sign()
                if lo_sign<0 or hi_sign<0:break
                ts.append(dict(value=t.text(),lower=low.text(),upper=high.text(),strict_inside=min(lo_sign,hi_sign)>0))
                values.append(t)
            if len(ts)!=2:continue
            for w in words:
                decision,=[row for row in cell['decisions'] if row['signs']==w]
                require(decision['status']=='at_most_one','Witness failed its signed uniqueness condition')
            sources=[]
            for c0,c1,i,j,mask in cell['source_rows']:
                if [c0,c1]!=cell['chart'] or mask!=1:continue
                width=Fraction(2,1<<cell['depth'])
                if all((t-A(width*k-1)).sign()>=0 and (A(width*(k+1)-1)-t).sign()>=0
                       for t,k in zip(values,(i,j))):
                    sources.append([i,j])
            require(sources,'Witness is outside every contributing frontier rectangle')
            matches.append(dict(chart=cell['chart'],indices=cell['indices'],upper_indices=uppers,
                                depth=cell['depth'],source_cells=sources,signs=signs,credited_signs=words,
                                parameters=ts,residuals_checked=bound_count))
        require(matches,'Witness does not select any terminal sheet')
        return matches

    def bind(self,points):
        matches=self._matches(points)
        require(len(matches)==1,'Witness does not select a unique terminal hull')
        return matches[0]

    def bind_all(self,points):
        """One record for each concrete signed frontier cell hit, including closed boundaries."""
        xyz_hash=digest_values([[v.text() for v in points[i]] for i in range(len(self.labels))])
        return [dict(chart=m['chart'],indices=cell,hull_indices=m['indices'],upper_indices=m['upper_indices'],
                     depth=m['depth'],signs=w,parameters=m['parameters'],residuals_checked=m['residuals_checked'],
                     source_pose_sha256=xyz_hash)
                for m in self._matches(points) for cell in m['source_cells'] for w in m['credited_signs']]


def digest_values(rows):
    return sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()

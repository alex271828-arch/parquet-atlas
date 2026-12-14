"""Count H82 second collars with one spoke per old boundary vertex.

Run with python3.10 from any working directory. All 348 residual H82 parents
are included. The initial disk is embedded. Distinct panels T, Q or P cover
individual boundary edges, without vertex-only wedges. A sequence of triangle
panels shares one outer tip. All remaining outer vertices are distinct.
The two preliminary columns group the Q/P case alone. Subsequent searches
project full Z collars, test curvature, partial Gram and spatial directions,
and establish simultaneous positive edge lengths. The TQP column reports the
surviving arity maps up to the stabilizer of the marked parent. Later columns
impose the complete residual pentagon-belt table, then the global vertex/face
count caps and symbolic direction Gram test. A passing map can still fail
spatial realization and global completion.
"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from parquet_c5_h82_next_links_export import main as export_z_words
import csv
import itertools
from pathlib import Path
import subprocess
import tempfile

from parquet_c5_h82_next_z_words import Table, cyclic_test, join_at_one_edge, read_templates
from parquet_c5_h82_gram import length_table
from parquet_c5_h82_snub_branch import pentagon_table

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'output'
ANGLES = [(60,)*3, (60,120,60,120), (60,60,120,120), (60,120,120,60)]


def boundary(cells):
    faces = [(tuple(range(5)), (108,)*5)]
    right, middle, left = [], [], [None]*5
    fresh = itertools.count(5).__next__
    for i,(panel,_,_) in enumerate(cells):
        j = (i+1)%5
        right.append(fresh()); left[j] = fresh() if panel else right[i]; middle.append(fresh())
        cycle = (j,i,right[i],left[j]) if panel else (j,i,right[i])
        faces.append((cycle,ANGLES[panel]))
    for i,(_,a,b) in enumerate(cells):
        for w,lo,hi in [(a,left[i],middle[i]),(b,middle[i],right[i])]:
            faces.append(((i,lo,fresh(),hi) if w else (i,lo,hi),ANGLES[w]))
    sectors, edges = defaultdict(list), defaultdict(list)
    for fi,(vs,word) in enumerate(faces):
        for a,b,angle in zip(vs,vs[1:]+vs[:1],word):
            sectors[a].append(angle); edges[tuple(sorted((a,b)))].append((a,b,fi))
    rim = {a:(b,f) for uses in edges.values() if len(uses)==1 for a,b,f in uses}
    a = min(rim); ordered = []
    while not ordered or a != ordered[0]:
        ordered.append(a); a=rim[a][0]
    assert len(ordered)==len(rim)==10+sum(bool(j) for cell in cells for j in cell)
    return [sectors[v] for v in ordered],[rim[v][1] for v in ordered]


def symmetry(edges):
    """Root dihedral actions that extend to the coloured rooted disk.

    Each exposed edge belongs to a named first-layer face. The cyclic order
    repeats a face ID only on the two exposed edges of a quadrilateral wedge.
    """
    n=len(edges); result=[]
    for k,sign in itertools.product(range(5),(1,-1)):
        action={}
        for i in range(5):
            j=(k+sign*i)%5
            action[i+1]=1+(j if sign==1 else (j-1)%5)
            for side in (0,1): action[6+2*i+side]=6+2*j+(side if sign==1 else 1-side)
        matches=[]
        for shift in range(n):
            perm=tuple((shift+sign*i)%n for i in range(n))
            if all(action[edges[i]]==edges[perm[i]] for i in range(n)): matches.append(perm)
        assert len(matches)<=1
        result.extend(matches)
    assert result and len(set(result))==len(result)
    return result


def main():
    templates,_=read_templates(); tables=[Table(t) for t in templates]
    transfer=join_at_one_edge(templates); lengths=length_table()
    with (OUT/'parquet-c5-h82-next-z-words.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['compatible_first_layer_with_lengths_and_tips']=='1']
    with (OUT/'parquet-c5-h82-second-layer.csv').open() as f:
        assert {r['cyclic_triples'] for r in csv.DictReader(f) if r['common_face_words_on_rim']=='1'}=={r['cyclic_triples'] for r in rows}
    inputs=[]; indices=[]; output=[]; strong=[]
    for row in rows:
        shape=row['cyclic_triples']; result=[shape,10+shape.count('Q'),0,0,0,0,0,0]
        choices=[[i for i in range(4) if int(c,16)&(1<<i)] for c in row['domains']]
        for ks in itertools.product(*choices):
            cells=[ks[i:i+3] for i in range(0,15,3)]
            fans,edges=boundary(cells)
            if any(sum(fan)>=240 for fan in fans): continue
            result[2]+=1
            singleton=[1<<k for k in ks]
            if not all(k<2 or tables[i].propagate(singleton[:],i) for i,k in enumerate(ks)): continue
            if not cyclic_test(singleton,transfer,lengths): continue
            result[3]+=1; perms=symmetry(edges); indices.append(len(output));
            field=[len(fans),len(perms),*[v for f in fans for v in (len(f),sum(f),max(f))],*[i for perm in perms for i in perm]]
            inputs.append(' '.join(map(str,field)))
            strong.append(([16*int(p!=0)+4*a+b for p,a,b in cells],perms))
        # This is observed for the 348 specific inputs. A further family with
        # multiple admissible inner word assignments would need union of masks.
        assert result[2]<=1
        output.append(result)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'transfer'; src=Path(__file__).with_suffix('.cpp')
        subprocess.run(['c++','-O3','-std=c++17',str(src),'-o',str(exe)],check=True)
        data=subprocess.run([str(exe)],input='\n'.join(inputs)+'\n',text=True,capture_output=True,check=True)
        strong_exe=Path(tmp)/'gram'; frontier=Path(tmp)/'frontier.txt'
        with frontier.open('w') as target, redirect_stdout(target): export_z_words()
        subprocess.run(['c++','-O3','-std=c++17',str(src.with_name(src.stem+'_gram.cpp')),'-o',str(strong_exe)],check=True)
        def checked(arg):
            cells,perms=arg
            result=subprocess.run([str(strong_exe),str(frontier)],input=' '.join(map(str,cells))+'\n',text=True,capture_output=True,check=True)
            node_count,leaves,*hits=result.stdout.split()
            sets=[set(),set(),set()]
            for hit in hits:
                mask,status,unknown=map(int,hit.split(':'));sets[0].add(mask)
                if status==2: sets[1].add(mask)
                elif unknown: sets[2].add(mask)
            def orbits(masks):
                representatives=set()
                for m in masks:
                    c=min(sum(1<<j for i,j in enumerate(perm) if m&(1<<i)) for perm in perms)
                    assert c in masks
                    representatives.add(c)
                return len(representatives)
            return [int(node_count),int(leaves),*[orbits(st) for st in sets]]
        with ThreadPoolExecutor(max_workers=6) as jobs: checks=list(jobs.map(checked,strong))
        tri_exe=Path(tmp)/'tqp'; tri_src=src.with_name(src.stem+'_tqp.cpp')
        subprocess.run(['c++','-O3','-std=c++17',str(tri_src),'-o',str(tri_exe)],check=True)
        pentagon_file = Path(tmp)/'pentagon.txt'
        assert pentagon_table(pentagon_file)==2041
        def checked_tqp(arg, include_p=False, symbolic=False):
            cells,perms=arg
            command=[str(tri_exe),str(frontier),'10000000']
            if include_p: command.append(str(pentagon_file))
            if symbolic: command.append('gram')
            result=subprocess.run(command,input=' '.join(map(str,cells))+'\n',text=True,capture_output=True,check=True)
            nodes,leaves,complete,*hits=result.stdout.split()
            n=len(perms[0]); powers=[3**i for i in range(n)]; projected=[set(),set(),set()]; plain=set()
            for h in hits:
                code,status=map(int,h.split(':'));digits=[code//p%3 for p in powers]
                rep=min(sum(d*powers[j] for j,d in zip(perm,digits)) for perm in perms)
                projected[0].add(rep)
                if status==2:projected[1].add(rep)
                elif status==3:projected[2].add(rep)
                if status==2 and 0 not in digits:plain.add(rep)
            projected[2]-=projected[1]
            return [int(nodes),int(leaves),int(complete),*[len(st) for st in projected],len(plain)]
        with ThreadPoolExecutor(max_workers=6) as jobs:
            tqp_results=list(jobs.map(checked_tqp,strong))
            with_p=list(jobs.map(lambda arg: checked_tqp(arg,True),strong))
            with_gram=list(jobs.map(lambda arg: checked_tqp(arg,True,True),strong))
    verdicts=data.stdout.splitlines(); assert len(verdicts)==len(indices)
    for r in output:r.extend([0]*5+[0,0,1,0,0,0,0]*2+[0,0])
    for i,v,extra in zip(indices,verdicts,checks):
        output[i][4:8]=map(int,v.split());output[i][8:13]=extra
    for i,tri in zip(indices,tqp_results):
        output[i][13:20]=tri
        if tri[2]: assert tri[-1]==output[i][11]
    for i,tri in zip(indices,with_p):
        output[i][20:27]=tri
        if output[i][15]: assert tri[4]<=output[i][17]
    for i,tri in zip(indices,with_gram):
        if not tri[2] or tri[5]: raise RuntimeError('incomplete symbolic Gram pass')
        output[i][27:]=[tri[4],tri[-1]]
        assert tri[4]<=output[i][24]
    with (OUT/'parquet-c5-h82-regular-branch.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['parent','old_rim_length','typings_with_two_slots','typings_after_first_layer_constraints','angular_curvature_indexed','angular_curvature_orbits','equal_spoke_length_indexed','equal_spoke_length_orbits','growth_nodes','typed_leaves','full_Z_Gram_length_order_orbits','full_Z_Gram_positive_lengths_orbits','undecided_length_orbits','TQP_nodes','TQP_typed_leaves','TQP_exhausted','TQP_full_Z_Gram_length_order_orbits','TQP_full_Z_Gram_positive_lengths_orbits','TQP_undecided_length_orbits','TQP_recovered_QP_orbits','P_test_nodes','P_test_typed_leaves','P_test_exhausted','P_test_before_lengths_orbits','P_test_positive_lengths_orbits','P_test_undecided_length_orbits','P_test_QP_subfamily_orbits','symbolic_Gram_and_lengths_orbits','symbolic_Gram_QP_subfamily_orbits']);writer.writerows(output)
    print('Parents exhausted:', sum(r[15] for r in output), 'of', len(output))
    print('Positive shared-length orbits:', sum(r[17] for r in output))
    print('After pentagon-belt propagation:', sum(r[24] for r in output))
    print('After global counts and symbolic Gram:', sum(r[27] for r in output))
    print('All-triangle control:', output[0][27])


if __name__=='__main__': main()

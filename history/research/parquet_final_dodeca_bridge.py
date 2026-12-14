"""Test every Atlas decoration for a B face. Rebuild each later map in the viewer
and compare the full set of its canonical IDs against the C10 and C5 passes.
Run python3.10 research/parquet_final_dodeca_bridge.py.
"""
from collections import Counter,defaultdict
from pathlib import Path
import gzip,json,hashlib,multiprocessing,subprocess
from parquet_dodecahedron_without_decagons import decagon_free_dodecahedra
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output'
JS=r"""
const fs=require('node:fs'),assert=require('node:assert/strict');
new Function(['host','atlas-data','atlas','geometry'].map(f=>fs.readFileSync(f+'.js','utf8')).join('\n;\n'))();
const corners=[];
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++){
 const p=[i,j,k],e=[];
 host.edges.forEach(([a,b],n)=>{if(p.includes(a)&&p.includes(b))e.push(1<<n)});
 if(e.length===3)corners.push([p,e.reduce((m,v)=>m|v)]);
}
assert.equal(corners.length,20);
function angle(p,a,b){
 const u=a.map((x,j)=>x-p[j]),v=b.map((x,j)=>x-p[j]);
 const c=u.reduce((z,x,j)=>z+x*v[j],0)/Math.hypot(...u)/Math.hypot(...v);
 const k=2*Math.PI/(Math.PI-Math.acos(c));assert(Math.abs(k-Math.round(k))<1e-7);
 return Math.round(k);
}
function emit(key,r,expectB){
 const {vertices:V,faces:F}=buildSolid(r);
 const faces=F.map(({v})=>[v,v.map((a,j)=>angle(V[a],V[v[(j+v.length-1)%v.length]],V[v[(j+1)%v.length]]))]);
 assert.equal(faces.some(([v,w])=>v.length===5&&w.includes(3)),expectB);
 if(!expectB)console.log(JSON.stringify([key,faces]));
}
let B={},checked=0;
for(const [key,groups] of Object.entries(atlas)){
 B[key]=0;
 for(const g of groups){
   // A corner face has 3 + incident bevels - collapsed panels sides.
   // It is mixed pentagonal iff this is 5. A center change affects only
   // corners with three collapsed panels. Cupolas add no mixed pentagon.
   const plain=[],one=[];
   for(const [p,m] of corners){
     const n=p.filter(i=>g.D.includes(i)).length;
     if(n===0)plain.push(m);
     if(n===1)one.push(m);
   }
   for(const [k,total] of g.counts.entries()){
     for(let q=0;q<total;q++){
       const S=bevels(g,k,q);let mask=0;
       for(const e of S)mask|=1<<e;
       let hit=false;
       for(const m of plain){
         const f=m&mask;
         if(f!==m&&(f&(f-1))!==0){hit=true;break;}
       }
       if(!hit)for(const m of one)if((mask&m)===m){hit=true;break;}
       if(hit)B[key]++;
       if(!hit||q===0||q===total-1)emit(key,{...g,S},hit);
       if(hit&&(q===0||q===total-1))checked++;
     }
   }
 }
}
emit('bare',{bare:true,D:[]},false);
console.log(JSON.stringify([null,{B,checked}]));
"""
def process(line):
    key,f=json.loads(line)
    if key is None:return None,f,None
    assert all(len(v)!=5 or set(w)=={5} for v,w in f)
    return key, fingerprint(map_code(f,None)), 'C10' if any(len(v)==10 for v,w in f) else 'C5'
def run():
    roots=json.load(gzip.open(OUT/'parquet-construction-roots.json.gz'))
    with gzip.open(OUT/'parquet-pass-10-maps.jsonl.gz') as z:
        next(z)
        c10={r['key'] for r in map(json.loads,z) if r['family'] in roots['skipped_dodecahedral_C10']}
    small=json.loads((OUT/'parquet-host-decoder/icosahedron-without-trapezoids.json').read_text())['types']
    c5=set(decagon_free_dodecahedra())|{k for k,r in small.items() if 'dodecahedral' in r['catalogue']}
    registered={'C10':c10,'C5':c5}
    hits=defaultdict(set)
    cells=defaultdict(Counter)
    p=subprocess.Popen(['node','-e',JS],cwd=OUT/'dodecahedral-explorer/dist',stdout=subprocess.PIPE)
    with multiprocessing.Pool(4) as pool:
        for cell,uid,sector in pool.imap(process,p.stdout,chunksize=64):
            if cell is None:
                summary=uid
                continue
            assert uid not in hits[sector] and uid in registered[sector],(uid,sector)
            hits[sector].add(uid)
            cells[cell][sector]+=1
    assert p.wait()==0
    assert hits==registered and len(c10)==48584 and len(c5)==6
    assert sum(summary['B'].values())==22916715
    for cell,n in summary['B'].items():cells[cell]['B']=n
    sizes=json.loads((ROOT/'tmp/final-large.json').read_text())['families'][0]['subtotals']
    assert {k:sum(row.values()) for k,row in cells.items()}==sizes
    result=dict(counts=cells,verified_B_samples=summary['checked'],C10=len(c10),C5=len(c5),
        later_sorted_id_lines_sha256=hashlib.sha256(''.join(k+'\n' for k in sorted(c10|c5)).encode()).hexdigest())
    print(result)
    (ROOT/'tmp/final-dodeca-bridge.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    assert __debug__
    run()

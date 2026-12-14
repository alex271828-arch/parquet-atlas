"""First valid Atlas link by original pass in each of the five large families.

Run python3.10 research/parquet_classification_large_passes.py after the final
bridge audits. The bridges already contain every non-B address in families 2–5.
Use the least address absent from their union for B. Family 1 needs just the
first cell: all three passes occur there, and its sole C5 type is the last
address in the cell. Decode the chosen addresses with the viewer's indexes and
verify the canonical angle-labelled map of each against its claimed pass.
"""
import gzip
import json
from subprocess import check_output

from parquet_final_bridge import ROOT, DIST, OUT, read, map_code, fingerprint
from parquet_final_dodeca_bridge import JS as DODECA
from parquet_pass_b_q9_marks import read_marks

TMP = ROOT / 'tmp'

def audit(name):
    return json.loads((TMP/f'final-{name}.json').read_text())

# The dodecahedral local index is sorted by the viewer on startup. Execute its
# actual setup before the DOM loop. The data file alone is in a different order.
SCRIPT = DODECA.split('const corners=')[0] + DODECA[DODECA.index('function angle'):DODECA.index('function emit')] + r"""
const load=f=>fs.readFileSync(f+'.js','utf8');
const input=JSON.parse(fs.readFileSync(0,'utf8'));
const sum=l=>l.reduce((a,b)=>a+b,0);
const setup=load('explorer').split('for (let m=0;m<4;m++)')[0];
const {rank,totals}=new Function('AtlasUI','return '+setup+'return {rank,totals};})();')({sum});
const found=[];
function dodeca(n){
  const g=atlas['0,0'].findLast(group=>group.start<=n);
  let i=n-g.start,k=0;
  while(i>=g.counts[k])i-=g.counts[k++];
  const S=bevels(g,k,i);
  assert.equal(rank(g,k,locate(g,S)),n);
  const {vertices:V,faces:F}=buildSolid({...g,S});
  const faces=F.map(({v})=>[v,v.map((a,j)=>angle(V[a],V[v[(j+v.length-1)%v.length]],V[v[(j+1)%v.length]]))]);
  const pass=faces.some(([v,w])=>w.slice().sort().join('')==='36666')?'B':
             faces.some(([v])=>v.length===10)?'C10':'C5';
  if(!found.some(a=>a.pass===pass))found.push({family:1,pass,hash:'#0-0-'+n,faces});
}
assert.equal(totals['0,0'],sum(Object.values(input.firstCell)));
for(let n=1;n<=32 && found.length<2;n++)dodeca(n);
assert.deepEqual(found.map(x=>x.pass).sort(),['B','C10']);
assert.equal(input.firstCell.C5,1);
dodeca(totals['0,0']);
assert.equal(found[2].pass,'C5');

const assets='rot-data rot-index rot-geometry ico-data ico-runs ico-rank ico-patterns ico-geometry '+
             'br-data br-index br-geometry bi-data bi-index bi-geometry';
const [R,RG,I,IG,BR,BRG,BI,BIG]=new Function(assets.split(' ').map(load).join('\n;\n')+
  '\nreturn [RotIndex,RotGeometry,IcoPatterns,IcoGeometry,BrIndex,BrGeometry,BiIndex,BiGeometry]')();
// Execute the actual cell sorting and prefix sums from the rotunda viewer,
// suppressing only the presentation of each table cell.
const rot=load('rotundas');
const kinds=rot.match(/const kinds = (\[[^;]+\]);/)[1];
const order=rot.slice(rot.indexOf('const cells = []'),rot.indexOf('function diagram'))
  .replace(/const tr=.+\n\s*tr.innerHTML=.+\n/,'')
  .replace(/const button=document[\s\S]*?tr.insertCell\(\).append\(button\);/,'');
const cells=new Function('cores','const kinds='+kinds+'; const poles=c=>c.R.filter(x=>x>=30).length;'+order+
  'return cells;')(R.cores);
assert.equal(cells.length,15);
for(const f of [2,3,4,5]){
  const expected=input.counts[f],byN=new Map(),byPass={};
  const put=(n,pass,id,mask)=>{
    assert(Number.isInteger(n)&&n>0&&n<=sum(Object.values(expected))&&!byN.has(n));
    byN.set(n,{pass,id,mask});
    if(!(pass in byPass)||n<byPass[pass])byPass[pass]=n;
  };
  if(f<=3){
    for(const [id,row] of Object.entries(input.later)){
      if(row.family!==f)continue;
      const c=(f===2?R:I).cores[row.index], i=row.rank;
      assert(i>=0&&i<(f===2?c.total:c.types));
      put((f===2?cells[c.cell].base+c.start:c.first)+i,row.sector,id,row.mask);
    }
  }else{
    for(const row of input.bevels){
      if(row.family!==f)continue;
      const c=(f===4?BR:BI).cores[row.index];
      assert.equal(row.first,f===4?c.start:c.first);
      assert.equal(row.uid,f===4?c.uid:c.core);
      for(const s of row.samples)if(!s.isB)put(s.n,s.sector,s.id,s.mask);
    }
  }
  const actual={B:sum(Object.values(expected))-byN.size};
  for(const {pass} of byN.values())actual[pass]=(actual[pass]||0)+1;
  assert.deepEqual(actual,expected);
  let b=1;
  while(byN.has(b))b++;
  byPass.B=b;
  for(const [pass,n] of Object.entries(byPass)){
    const saved=byN.get(n);
    let c,mask,G,hash='#type-'+n;
    if(f===2){
      const cell=cells.findLast(t=>t.base<n);
      const local=n-cell.base;
      c=cell.list.findLast(t=>t.start<=local);
      mask=R.masks(c)[local-c.start];
      assert.equal(c.start+R.rank(c,mask),local);
      hash='#'+[cell.kind,cell.p,local].join('-');
      G=RG;
    }else if(f===4){
      ({core:c,mask}=BR.type(n));
      G=BRG;
    }else{
      ({ref:c,mask}=(f===3?I:BI).lookup(n));
      G=f===3?IG:BIG;
    }
    if(saved)assert.equal(mask,saved.mask);
    const faces=G.build(c,mask).faces.map(g=>[g.v,g.angles]);
    found.push({family:f,pass,hash,faces,id:saved?.id});
  }
}
process.stdout.write(JSON.stringify(found));
"""

def generate():
    matrix=audit('pass')
    counts={i:{k:n for k,n in zip(matrix['passes'],row) if n}
            for i,row in enumerate(matrix['rows'][:5],1)}
    first=audit('dodeca-bridge')['counts']['0,0']
    assert first['C5']==1 and set(first)==set(counts[1])
    args=dict(firstCell=first,counts=counts,later=audit('bridge-later')['later'],
              bevels=audit('bevel-bridge')['cores'])
    entries=json.loads(check_output(['node','-e',SCRIPT],input=json.dumps(args).encode(),cwd=DIST))
    roots=read('parquet-construction-roots.json.gz')['types']
    result={f:{} for f in counts}
    for row in entries:
        f,sector=row['family'],row['pass']
        code=map_code(row['faces'],None)
        uid=fingerprint(code)
        assert bool(read_marks(code)[2])==(sector=='B')
        if sector!='B':
            if f==1 and sector=='C10':
                with gzip.open(OUT/'parquet-pass-10-maps.jsonl.gz','rt') as maps:
                    next(maps)
                    assert any(r['key']==uid for r in map(json.loads,maps))
            else:
                assert roots[uid]['sector']==sector
            if f!=1:
                assert row['id']==uid
        assert sector not in result[f]
        result[f][sector]=row['hash']
    for f in result:
        assert result[f].keys()==counts[f].keys()
        result[f]={s:result[f][s] for s in counts[f]}
    return result

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for the index checks')
    links=json.dumps(generate(),indent=2)+'\n'
    (TMP/'classification-large-passes.json').write_text(links)
    print(links)

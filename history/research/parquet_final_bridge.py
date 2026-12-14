"""Crosswalk the Atlas rotunda and midpoint indexes directly to census fibers.

Run python3.10 research/parquet_final_bridge.py from the project root.
Build actual Atlas surfaces at the first and last admissible openings per core,
canonicalize the angle-labelled maps, then contract ordinary edges and reverse.
Indexes in the result are zero-based RotIndex and IcoPatterns core positions.
"""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from subprocess import check_output

from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output'
DIST = OUT / 'dodecahedral-explorer' / 'dist'

IMPORTS = r"""
const fs=require('node:fs');
const names='rot-data rot-index rot-geometry ico-data ico-runs ico-rank ico-patterns ico-geometry';
const [R,RG,I,IG]=new Function(names.split(' ').map(n=>fs.readFileSync(n+'.js','utf8')).join('\n;\n')+
    '\nreturn [RotIndex,RotGeometry,IcoPatterns,IcoGeometry]')();
"""
VIEWER = IMPORTS + r"""
function samples(geometry,c,masks){
  return [...new Set(masks)].map(mask=>{
    const mesh=geometry.build(c,mask);
    return {mask,faces:mesh.faces.map(f=>[f.v,f.angles])};
  });
}
const rot=R.cores.map((c,index)=>{
  const masks=R.masks(c);
  return {family:2,index,join:c.kind,word:c.word,restored:c.R,count:c.total,
          samples:samples(RG,c,[masks[0],masks[c.total-1]])};
});
const ico=I.cores.map((c,index)=>({
  family:3,index,cut:c.cut,count:c.types,
  samples:samples(IG,c,[I.lookup(c.first).mask,I.lookup(c.first+c.types-1).mask])
}));
process.stdout.write(JSON.stringify([...rot,...ico]));
"""

def read(file):
    with (gzip.open if file.endswith('gz') else open)(OUT/file,'rt') as stream:
        return json.load(stream)

def audit():
    rows=json.loads(check_output(['node','-e',VIEWER],cwd=DIST))
    fibers=read('parquet-pass-b-union/ordinary-core-union.json')['fibers']
    codes=read('parquet-pass-b-union/residual-core-codes.json.gz')
    later=read('parquet-construction-roots.json.gz')['types']
    extra=defaultdict(Counter)
    wheels=read('parquet-pass-b-union/double-wheel-vertex-families.json')['families']
    expected={2:{uid for group in wheels.values() for uid in group['choices']},
              3:{r['id'] for r in read('parquet-core-seed-search/icosahedral-cuts.json')['types'] if r['midpoint_type']}}
    for datum in later.values():
        extra[datum['core']][datum['sector']]+=1
    seen=set()
    stats={f:Counter() for f in (2,3)}
    for row in rows:
        family=row['family']
        tally=stats[family]
        sample_ids=[]
        code=None
        for sample in row.pop('samples'):
            body=map_code(sample['faces'],None)
            candidate,k=contract(body)
            assert k==sample['mask'].bit_count()
            assert code is None or candidate==code
            code=candidate
            key=fingerprint(body)
            sample_ids.append(key)
            if key in later:
                assert later[key]['core']==fingerprint(code) and later[key]['opened_sites']==k
                tally['later_samples']+=1
        assert len(set(sample_ids))==len(sample_ids)==min(row['count'],2)
        uid=fingerprint(code)
        assert uid not in seen
        seen.add(uid)
        b=fibers[uid]['types'] if uid in fibers else 0
        if b:
            assert tuple(map(tuple,codes[uid]))==code
            assert sum(fibers[uid]['disjoint_counts'].values())==b
            tally['pass_B_cores']+=1
        else:
            assert family==3 and row['count']==1 and uid in later and later[uid]['core']==uid
        assert row['count']==b+sum(extra[uid].values()),(row,uid,b,extra[uid])
        row.update(id=uid,B=b,later=dict(extra[uid]),sample_ids=sample_ids)
        tally.update(cores=1,count=row['count'],B=b,samples=len(sample_ids))
        tally.update(extra[uid])
    assert stats[2]['cores']==779 and stats[3]['cores']==82
    for f in stats:
        found={r['id'] for r in rows if r['family']==f}
        assert found==expected[f]
        print(f,stats[f])
    return dict(summary=stats,cores=rows)

if __name__=='__main__':
    result=audit()
    dest=ROOT/'tmp'/'final-bridge.json'
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+'\n')

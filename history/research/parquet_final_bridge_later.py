"""Verify every later-pass type in the two bridge families, using the shipped viewer.

Run after parquet_final_bridge.py. For each admissible representative, detect B
faces from the fully open angle map. Closing a contact replaces two adjacent
6s by one 3 on each of its two incident faces. A face in 3s and 6s with five
corners then has exactly one 3 and four 6s, precisely the pass-B face.
"""
import json
from collections import Counter
from subprocess import Popen, PIPE
from parquet_final_bridge import ROOT, DIST, IMPORTS, read, map_code, fingerprint

TEST = IMPORTS + r"""
function noB(geo,c,full) {
  const mesh=geo.build(c,full);
  let constraints=[];
  for(const {v,angles} of mesh.faces){
    if(angles.some(x=>x!==3 && x!==6))continue;
    let local=0;
    for(const {site,v:[a,b]} of mesh.opened){
      if(v.includes(a) && v.includes(b)){
        const j=v.indexOf(a),k=v.indexOf(b);
        if(Math.abs(j-k)!==1 && Math.abs(j-k)!==v.length-1)throw Error('edge');
        if(angles[j]!==6||angles[k]!==6)throw Error('endpoint');
        local|=1<<site;
      }
    }
    if(v.length>=5)constraints.push([local,v.length-5]);
  }
  return m=>{
    for(let j=0;j<constraints.length;j++){
      const q=constraints[j];
      if(R.popcount(q[0]&~m)===q[1])return false;
    }
    return true;
  }
}
for(const family of [2,3]){
  const rot=family===2,geometry=rot?RG:IG,cores=rot?R.cores:I.cores;
  for(const [index,c] of cores.entries()){
    const masks=rot?R.masks(c):null,count=rot?c.total:c.types;
    const later=noB(geometry,c,rot?c.available:I.maskOf(c.contacts));
    let n=0;
    for(let r=0;r<count;r++){
      const m=rot?masks[r]:I.lookup(c.first+r).mask;
      if(!later(m))continue;
      n++;
      const faces=geometry.build(c,m).faces.map(f=>[f.v,f.angles]);
      process.stdout.write(JSON.stringify([family,index,r,m,faces])+'\n');
    }
    process.stdout.write(JSON.stringify([family,index,count,n])+'\n');
  }
}
"""

def audit():
    rows=json.loads((ROOT/'tmp/final-bridge.json').read_text())['cores']
    register={(r['family'],r['index']):r for r in rows}
    wanted={r['id'] for r in rows}
    later={uid:r for uid,r in read('parquet-construction-roots.json.gz')['types'].items() if r['core'] in wanted}
    hits={}
    done=set()
    checks={f:Counter() for f in (2,3)}
    with Popen(['node','-e',TEST],cwd=DIST,stdout=PIPE) as job:
        for line in job.stdout:
            f,i,*record=json.loads(line)
            core=register[f,i]
            if len(record)==2:
                n,k=record
                assert n==core['count'] and n-k==core['B'],(f,i,n,k,core)
                assert (f,i) not in done
                done.add((f,i))
                checks[f].update(indexed=n,B=n-k,later=k)
                continue
            r,m,faces=record
            uid=fingerprint(map_code(faces,None))
            assert uid not in hits
            witness=later[uid]
            assert core['id']==witness['core'] and m.bit_count()==witness['opened_sites']
            hits[uid]=dict(family=f,index=i,rank=r,mask=m,sector=witness['sector'])
            checks[f][witness['sector']]+=1
        assert job.wait()==0
    assert set(register)==done and hits.keys()==later.keys()
    return dict(summary=checks,later=hits)

if __name__=='__main__':
    result=audit()
    print(result['summary'])
    (ROOT/'tmp/final-bridge-later.json').write_text(json.dumps(result,indent=2)+'\n')

"""Read the browser's facet cycles and compare their full angle-labelled map IDs."""
import subprocess,json
from pathlib import Path
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint

SCRIPT="""
const fs=require('fs');
eval(fs.readFileSync('wheel-data.js','utf8')+fs.readFileSync('wheel-index.js','utf8')+`
for(const t of Wheels.templates){
    const gs=JSON.parse(fs.readFileSync('wheels/'+t.number+'.json','utf8'));
    for(const s of Wheels.types.slice(t.first,t.first+t.size)){
        const m=Wheels.mesh(s,gs);
        const [uid,pass]=gs[s.c.index].info[s.idx];
        console.log(JSON.stringify([s.n,uid,pass,m.faces.map(f=>[f.v,f.angles])]));
    }
}`);
"""
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    p=subprocess.Popen(['node','-e',SCRIPT],cwd=root/'output/dodecahedral-explorer/dist',stdout=subprocess.PIPE)
    seen=set()
    for i,line in enumerate(p.stdout,1):
        n,uid,sector,faces=json.loads(line)
        assert n==i and uid not in seen
        c=map_code(faces,None)
        assert uid==fingerprint(c), (n,uid)
        seen.add(uid)
    assert p.wait()==0 and len(seen)==34324
    print('Verified angle-labelled facet cycles for all',len(seen),'browser entries.')


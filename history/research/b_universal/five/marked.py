import json,sys
from pathlib import Path
import shutil
work=Path(sys.argv[1])
menu=sys.argv[2]
out=work/sys.argv[3]
out.mkdir(exist_ok=True)
for f in ['pins','vertex_domains.hpp','metric.hpp','dyadic.hpp']:
    shutil.copy(work/f,out/f)
words=json.loads((work/'menu.json').read_text())[0]
data=(work/menu).read_text().splitlines()
nw,nt=map(int,data[0].split())
seen=set()
with (out/'marks').open('w') as f:
    for line in data[3+nw:3+nw+nt]:
        q,isz,n,*rest=map(int,line.split())
        if q in seen:continue
        seen.add(q)
        ids=rest[:-2:2]
        w=[words[i] for i in ids]
        if w[0][0] in '45':continue
        acute=[i for i,x in enumerate(w) if x[0]=='3']
        K={'33333':6,'3535':5,'3434':4,'3333':3,'355':1}
        # For three identical alternating stars, all three markings
        # differ by rotation of the root. Keep all marks everywhere else.
        for left in (acute[:1] if w==['3535']*3 else acute):
            j=[K.get(x,0) if i in acute and i!=left else 0 for i,x in enumerate(w)]
            if all(j[i] or i==left for i in acute):
                print(q,n,*j,*w,file=f)
def edit(name,pairs):
    s=(work/name).read_text()
    for a,b in pairs:
        assert s.count(a)==1,a
        s=s.replace(a,b)
    (out/name).write_text(s)
edit('parallel.cpp',[

 ('    int lo = stoi(argv[4]), hi = 12;', '''    ifstream hold("marks");
    int i,q;
    string tmp;
    vector<vector<int>> marked;
    while(hold>>i>>q){
        if(i<0||i>=int(root.size())||marked.size()>=4096||q!=root[i].size())throw runtime_error("mark");
        for(int k=0;k<q;k++)hold>>required_cut[marked.size()][k];
        for(int k=0;k<q;k++){
            if(!(hold>>tmp))throw runtime_error("bad mark table");
        }
        marked.push_back(root[i]);
    }
    if(!hold.eof()||marked.empty())throw runtime_error("empty or invalid mark file");\n    root=marked;
    required.assign(root.size(),1);
    int lo = stoi(argv[4]), hi = 12;'''),
 ('if (bool(required[i]) != (i < n) || (i < n) != (root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]]))','if (i>=n || root[i].size()<3 || root[i].size()>4)'),
])
edit('worker.hpp',[('int root_family, grid = 0;','int root_family, grid = 0,required_cut[4096][5];'),
 ('    return p.family < 0 ? 0\n                        : (p.family < root_family ? p.terminal & ~required[p.family] : p.terminal);','    return p.terminal;'),
 ('r.max_extension_family < root_family ? r.longer & ~lower : r.longer;','r.longer;')])
edit('rim.hpp',[('return q.family>=root_family || q.max_extension_family>=root_family;', 'return q.family>=0 || q.max_extension_family>=0;')])
edit('narrow.hpp',[('    uint64_t dirty=(1ULL<<s.vertex_count)-1;', '''
    if(!flex::initialized)flex::init();
    for(int v=0;v<::root[root_family].size();++v){
        int k=required_cut[root_family][v];
        if(k<3)continue;
        int b=first_d[v];
        for(int d=b;d<b+star[word[b]].valence;d++){
            iv[d]=cap(iv[d],flex::model[k]);
            if(!iv[d].ok())return false;
            int h=s.twin[d];
            if(h>=0)iv[h]=iv[d];
        }
    }
    uint64_t dirty=(1ULL<<s.vertex_count)-1;''')])
edit('flex.hpp',[('    for(int d=0;d<s.dart_count;d++){\n        if(!put(d,','''    for(int d=0;d<s.dart_count;d++){
        if(owner[d]<::root[root_family].size()){
            int k=required_cut[root_family][owner[d]];
            if(k>=3&&!put(d,key[k]))return false;
        }
        if(!put(d,''')])


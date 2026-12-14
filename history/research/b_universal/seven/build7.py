"""Build the unmarked vertex worker with six-sided paths and the full triangular grid."""
import sys,subprocess,os,shlex
from pathlib import Path
from menu import menu,HERE
from build import build,edit
import pins

def build7(t,create=True):
    t.mkdir(parents=True,exist_ok=True)
    if create:menu(t)
    build(t,False)
    pins.write(t)
    edit(t/'worker.hpp',[
      ('closed_folds[5] = {}, open_folds[5]', 'closed_folds[6] = {}, open_folds[6]'),
      ('Cells cells[5]', 'Cells cells[6]'),
      ('int edges[5]', 'int edges[6]'),
      ('k < 3 || k > 5','k < 3 || k > 6'),
      ('(n==5 && x!=108)', '(n==5 && x!=108 && x!=60 && x!=120) || (n==6 && x!=120)'),
      ('a.trapezoids < 1 || ','')])
    edit(t/'parallel.cpp',[
      ('int starts[5]', 'int starts[6]'),
      ('(root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]])',
       '(root[i].size()>=5 && sector[root[i][0]]!=108)')])
    f=t/'flex.hpp'
    s=f.read_text()
    a=s.index('        if(m<3)continue;')
    b=s.index('    }\n    return true;\n}',a)
    s=s[:a]+"""        if(m<3)continue;
        if(open){
            // One remaining exterior turn of 60 forces a single 120
            // corner without a cut. An open R is equally forced.
            int remaining=360;
            for(int j=0;j<m;j++)remaining-=180-k[j];
            if(remaining!=60 && !(k[0]==90 && remaining==90))continue;
            if(m>=6)throw runtime_error("long arc");
            k[m]=180-remaining;e[m]=edge[prev_d[start]];z[m]=-1;m++;
        }
        for(int axis=0;axis<2;axis++){
            row.clear();
            int u=1,v=0;
            for(int j=0;j<m;j++){
                int c=axis?v:u;
                row.add(e[j],c);row.add(z[j],c);row.add(z[(j+1)%m],c);
                int next=k[(j+1)%m];
                if(next==90){int w=u;u=-v;v=w;}
                else for(int step=0;step<120/next;step++){int w=u;u=-v;v=w+v;}
            }
            if(u!=1||v!=0)throw runtime_error("turn sum");
            if(!insert())return false;
        }
""" +s[b:]
    a=s.index('    // Try the first site')
    b=s.index('\n}',a)
    # A B already present in D can survive with no cuts.
    s=s[:a]+'''    fuel=500;
    return trial(s,a,iv,allowed,60);''' +s[b:]
    f.write_text(s)
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-O3','-std=c++20','parallel.cpp','-o','search'],cwd=t,check=True)
if __name__=='__main__':build7(Path(sys.argv[1]).resolve(),len(sys.argv)==2)


"""Reuse the five-word marked start rule on the residual table containing H."""
from pathlib import Path
import sys,shutil,shlex,subprocess,os
here=Path(__file__).resolve().parent
def make(work):
    target=work/'marked'
    src=(here.parent/'five/marked.py').read_text()
    old='(root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]])'
    assert src.count(old)==1
    src=src.replace(old,'(root[i].size()>=5 && sector[root[i][0]]!=108)')
    (work/'mark.py').write_text(src)
    subprocess.run([sys.executable,'-B',work/'mark.py',work,'ordered/remainder','marked'],check=True)
    shutil.copy(work/'ordered/remainder',target/'table')
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-O3','-std=c++20','parallel.cpp','-o','search'],cwd=target,check=True)
    print('marks',len((target/'marks').read_text().splitlines()))
if __name__=='__main__':make(Path(sys.argv[1]).resolve())

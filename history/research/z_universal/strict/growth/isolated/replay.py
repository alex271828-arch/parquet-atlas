from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json, os, sys, subprocess, argparse, tempfile
def stars():
    for n in (3,4,5):
        for t in product("356",repeat=n):
            w="".join(t)
            a=[dict(zip("356",(60,108,120)))[c] for c in w]
            if 2*max(a)>=sum(a) or sum(a)>=360:continue
            h=12-2*w.count("3")-4*(n-w.count("3"))
            if h<=2:yield w

def side(w):
    if w[-1]=='5':return False
    return w[0]=='6' or (w[0]=='3' and w[1]!='5' and w<=w[0]+w[:0:-1])

def check(exe,scope,workers):
    def solve(t):
        w,only=t
        env=dict(os.environ)
        env.pop("ONLY",None)
        if only:env["ONLY"]=only
        line=subprocess.check_output([str(exe),'300000']+(['--side'] if len(w)==1 else []),
              env=env,text=True,input=' '.join(w)+'\n').split()
        if line[:len(w)]!=w or line[len(w)] not in ('excluded','open','budget'):raise ValueError(line)
        extra=list(map(int,line[len(w)+1:]))
        if line[len(w)]=='excluded' and extra[0]%2==0:raise ValueError(line)
        return dict(words=w,exception=only,verdict=line[len(w)],nodes=extra[0],depth=extra[1])
    jobs=[([v],None) for v in stars() if side(v)]
    tasks=[(w,None) for i,w in scope.items() if i!='201']
    with ThreadPoolExecutor(workers) as e:
        first=list(e.map(solve,jobs+tasks))
        follow=[(r['words'],x) for r in first if r['verdict']!='excluded' and len(r['words'])==4
                for x in ('3336','366','356','5333','553')]
        second=list(e.map(solve,follow))
    first.sort(key=lambda r:r['words'])
    second.sort(key=lambda r:(r['words'],r['exception']))
    open_cases={}
    for i,w in scope.items():
        if i=="201":
            left=[r["words"][0] for r in first if len(r["words"])==1 and r["verdict"]!="excluded"]
        else:
            left=[r["exception"] for r in second if r["words"]==w and r["verdict"]!="excluded"]
        if left:open_cases[i]=left
    return dict(collars=scope,excluded=len(scope)-len(open_cases),remaining=open_cases,broad=first,split=second)

def selection(roots):
    if len(roots)!=437 or roots[201]!=['43333']*4:raise ValueError('rectangle menu')
    selected={}
    for i,w in enumerate(roots):
        if not all(v.count('4')==1 for v in w):continue
        h=sum(9-2*v.count("3")-4*(v.count("5")+v.count("6")) for v in w)
        if h>6:continue
        if h!=4:raise ValueError(w)
        selected[str(i)]=w
    if len(selected)!=110:raise ValueError(len(selected))
    return selected

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--menu',type=Path,help="menu.json from the rectangle generator")
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        here=Path(__file__).resolve().parent
        if args.menu:roots=json.loads(args.menu.read_text())[1]
        else:
            sys.path.insert(0,str(here.parent))
            from run import menu
            roots=list(map(list,menu(Path(tmp)/"table")[1]))
        exe=Path(tmp)/'test'
        subprocess.run(['c++','-std=c++20','-O3',str(here/'isolated.cpp'),'-o',str(exe)],check=True)
        res=check(exe,selection(roots),args.workers)
        args.output.write_text(json.dumps(res,indent=2)+'\n')
        print(res['excluded'],res['remaining'])

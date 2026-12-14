"""Remove earlier trapezoid collars before growing one range of roots."""
from pathlib import Path
import sys
def write(src,out,start):
    data=src.read_text().splitlines()
    nw,nt=map(int,data[0].split())
    i=3+nw
    body=[]
    for line in data[i:i+nt]:
        num,r=line.split(' ',1)
        if int(num)<start:
            assert r.split()[0]=='1' and r.split()[-1]=='1'
        else:body.append(f'{int(num)-start} {r}')
    out.write_text('\n'.join([f'{nw} {len(body)}',*data[1:i],*body,*data[i+nt:]])+'\n')
if __name__=='__main__':write(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))


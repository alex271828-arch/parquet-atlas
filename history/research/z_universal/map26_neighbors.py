"""Boolean-matrix implementation of the whole-neighborhood test on dense collars."""
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import collars  # Adds the shared spherical-link and collar libraries to the module path.
from eight_neighborhood import flags, options, rot

def run(rows, executable):
    tiles=flags(rows)
    index={t:i for i,t in enumerate(tiles)}
    incoming=defaultdict(list)
    for j,t in enumerate(tiles):
        incoming[t[0][0],rot(t[-1][0])].append(j)
    def rooted(row):
        return tuple((w,row['edge_cells'][(i+1)%len(row['fans'])]) for i,w in enumerate(row['fans']))
    ts=[rooted(r) for r in rows]
    starts=[min(options(r)) for r in rows]
    inp=[f'{len(tiles)} {len(rows)}']
    for t in tiles:
        flip=tuple((t[-i][0][0]+t[-i][0][:0:-1],t[-i-1][1]) for i in range(len(t)))
        args=[index[rot(t,-1)],index[rot(t,1)],index[flip],len(t[0][0])-2]
        neighbors=[j for j in incoming[rot(t[0][0]),t[1][0]] if t[0][1]&tiles[j][-1][1]]
        inp.append(' '.join(map(str,[*args,len(neighbors),*neighbors])))
    for t in starts:inp.append(' '.join(map(str,[len(t),*(index[rot(t,i)] for i in range(len(t)))])))
    result=subprocess.run([executable],capture_output=True,check=True,text=True,input='\n'.join(inp)+'\n')
    lines=result.stdout.splitlines()
    assert len(lines)==len(tiles)
    adj=[tuple(map(int,line.split())) for line in lines]
    output=[]
    for row,t in zip(rows,ts):
        if not adj[index[t]]:continue
        masks=[0]*len(t)
        for i in range(len(t)):
            for j in adj[index[rot(t,i)]]:masks[(i+1)%len(t)]|=t[i][1]&tiles[j][-1][1]
        if not all(masks):raise ValueError('inconsistent neighborhood output')
        output.append(dict(fans=row['fans'],edge_cells=masks))
    return output


if __name__=='__main__':
    from argparse import ArgumentParser
    import json
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('angular',type=Path)
    parser.add_argument('balances',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    all_rows=json.loads(a.angular.read_text())['rows']
    survivors=[]
    total=0
    with TemporaryDirectory() as d:
        exe=Path(d)/'neighbors'
        subprocess.run(['c++','-O3','-std=c++17',Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
        for line in a.balances.read_text().splitlines():
            rec=json.loads(line)
            for mult in rec['multiplicities']:
                selected=[all_rows[i] for i,n in mult]
                if len(run(selected,exe))==len(selected):survivors.append([rec['profile'],mult])
                total+=1
    a.output.write_text(json.dumps(survivors,separators=(',',':'))+'\n')
    print(total,'complete collar inventories tested,',len(survivors),'survive')

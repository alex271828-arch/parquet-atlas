"""Build contiguous intervals and classification-table membership for the face filter.

Run python3.10 research/parquet_filter_atoms.py after the classification and
face-mask generators. The only output is tmp/filter-atoms.json. Atom numbers
are zero-based. Ordinals count from one within each family, including when
the viewer's displayed type number resets within a cell.
"""
from collections import Counter
from itertools import groupby
import json
import re

import parquet_classification_links as links

tmp=links.root/'tmp'
atlas=links.a
ledger=links.p


def viewer_rows(name):
    raw=(links.dist/(name+'-data.js')).read_text().split('=',1)[1].strip().rstrip(';')
    return json.loads(raw)['types']


def build():
    atoms=[]
    urls=[]
    tables={}
    totals=Counter()

    def add(f,n,start=None,url=None):
        first=totals[f]+1
        assert n>0 and f>=(atoms[-1][0] if atoms else 1)
        assert start is None or first==start,(f,first,start)
        totals[f]+=n
        urls.append(url or links.target(f,first))
        atoms.append([f,first,n])
        return len(atoms)-1

    # Dodecahedra and paired rotundas have local type numbering.
    d=links.read('filter-1')['cells']
    tables['seats']=[]
    for x in sorted(atlas['dodeca'],key=lambda r:(r['m'],r['u']))+[None]:
        key=f"{x['m']},{x['u']}" if x else 'bare'
        n=x['types'] if x else 1
        assert d[key]['count']==n
        suffix='#'+key.replace(',','-')+'-1' if x else '#bare'
        tables['seats'].append([add(1,n,d[key]['first'],links.target(1,suffix))])

    cells=links.read('filter-rot-ico')['summary'][0]['cells']
    assert [(c['kind'],c['p']) for c in cells]==[(k,p) for k in links.kinds for p in range(3)]
    rot={}
    for cell in cells:
        kind,pole=cell['kind'],cell['p']
        assert totals[2]==cell['base']
        steps=[]
        for j,tips,_,_,_,counts in links.rot['rows']:
            if links.rot['joins'][j][0]==kind and sum(t>=30 for t in tips)==pole:
                steps.append((j,sum(counts)))
        for j,group in groupby(steps,key=lambda x:x[0]):
            n=sum(r[1] for r in group)
            assert (j,pole) not in rot and n==atlas['joins'][j]['rows'][pole]
            local=totals[2]+1-cell['base']
            rot[j,pole]=add(2,n,url=links.target(2,f'#{kind}-{pole}-{local}'))
        assert totals[2]==cell['base']+cell['total']
    tables['joins']=[[[i for (j,q),i in rot.items() if q==p and atlas['joins'][j]['kind']==kind]
                      for p in range(3)] for kind in links.kinds]
    tables['seams']=[[[rot[j,p]] if (j,p) in rot else [] for p in range(3)] for j in range(22)]

    patterns=atlas['midpoint']
    ids=[add(3,r['types'],r['first']) for r in patterns]
    tables['patterns']=[[i] for i in ids]
    tables['midpoint']=[[[i for r,i in zip(patterns,ids) if r['k']==k and r['rule']==rule]
                          for rule in ('free','balance','cycles')] for k in range(13)]

    for f,key,axis in [(4,'br','p'),(5,'bi','k')]:
        cells={}
        for pair,records in groupby(atlas[key],key=lambda x:(x['b'],x[axis])):
            assert pair not in cells
            offset=totals[f]
            n=0
            for r in records:
                assert r['first']==offset+n+1
                n+=r['types']
            cells[pair]=add(f,n)
        tables[key]=[[[cells[b,t]] if (b,t) in cells else [] for b in range(1,max(b for b,_ in cells)+1)]
                     for t in sorted({t for _,t in cells})]
        tables[key+'-cores']=[[cells[pair]] for pair in sorted(cells)]

    for f,key in enumerate(['wheels','diamonds','one','empty','paths','triangles','prisms','cycles'],6):
        if f in (9,12):
            # Compare each entire contiguous run with the stored totals.
            rows=viewer_rows('no-contacts' if f==9 else 'prisms')
            fields=('g','s') if f==9 else ('seed','kind')
            runs={}
            for pair,items in groupby(rows,key=lambda x:tuple(x[a] for a in fields)):
                assert pair not in runs,(f,pair)
                start=links.small[key][','.join(map(str,pair))]
                runs[pair]=add(f,len(list(items)),start)
            if f==9:
                tables['variants']=[[runs[r['g'],r['s']]] for r in atlas[key]]
                tables[key]=[[i for (g,_),i in runs.items() if g==u] for u in sorted({g for g,_ in runs})]
                assert [atoms[i][2] for i, in tables['variants']]==[r['types'] for r in atlas[key]]
            else:
                tables[key]=[[[runs[r['seed'],k]] if n else [] for k,n in enumerate(r['rows'])]
                             for r in atlas[key]]
                assert [[atoms[c[0]][2] if c else 0 for c in row] for row in tables[key]]==[r['rows'] for r in atlas[key]]
        else:
            forms=atlas[key]
            ids=[add(f,r['types'],r['first']) for r in forms]
            detail={7:'diamonds',13:'cycle_forms'}.get(f,key+'-forms')
            tables[detail]=[[i] for i in ids]
            if f!=7:
                tables[key]=[[i for r,i in zip(forms,ids) if r['shape']==k]
                             for k in sorted({r['shape'] for r in forms})]

    assert [totals[f] for f in range(1,14)]==ledger['row_totals']
    assert totals.total()==ledger['grand_total']==53319718
    verify(atoms,urls,tables)
    return dict(atoms=atoms,tables=tables)


def verify(atoms,urls,tables):
    destinations={k:v for k,v in links.destinations.items()
                  if not k.startswith(('pass-','family-')) and k!='summary'}
    assert destinations.keys()==tables.keys()
    matrix={'joins':3,'seams':3,'midpoint':3,'br':3,'bi':6,'prisms':3}
    html=(links.dist/'classification.html').read_text()
    # The published classification supplies independent unfiltered counts,
    # while links.destinations fixes column order and target addresses.
    def check(ids,to,html_cell):
        assert links.first(urls[i] for i in ids)==to
        value=links.plain(html_cell).strip().replace(',','')
        n=int(value) if value not in ('–','—','') else 0
        assert n==sum(atoms[i][2] for i in ids),(key,to,n,ids)
    for key,rows in tables.items():
        links_by_row=destinations[key]
        table=re.search(r'<table\b[^>]*data-table="'+re.escape(key)+r'"[^>]*>.*?<tbody[^>]*>(.*?)</tbody>',html,re.S)
        assert table,key
        stored=re.findall(r'<tr\b[^>]*>(.*?)</tr>',table[1],re.S)
        assert len(stored)==len(rows)==len(links_by_row),(key,len(rows),len(stored))
        coverage=[]
        for row,targets,markup in zip(rows,links_by_row,stored):
            cells=re.findall(r'<t[dh]\b[^>]*>(.*?)</t[dh]>',markup,re.S)
            if key in matrix:
                assert len(row)==len(targets)==matrix[key]
                for ids,(col,to) in zip(row,targets.items()):
                    check(ids,to,cells[col])
                ids=sorted(i for cell in row for i in cell)
                target=links.first(targets.values())
            else:
                ids,target=row,targets
            check(ids,target,cells[-1])
            coverage.extend(ids)
        assert len(set(coverage))==len(coverage),key
        f=atoms[coverage[0]][0]
        expected={i for i,a in enumerate(atoms) if a[0]==f}
        if key=='seams':
            expected={i for cell in tables['joins'][0] for i in cell}
        assert set(coverage)==expected,key


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    result=build()
    (tmp/'filter-atoms.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(result['atoms']),'intervals',dict(Counter(r[0] for r in result['atoms'])))
    print(len(result['tables']),'tables',sum(map(len,result['tables'].values())),'rows')

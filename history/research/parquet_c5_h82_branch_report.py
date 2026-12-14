"""Combine exhaustive size bands, an unrestricted sweep, and independently checked families."""
import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'output'


def indexed(path):
    with path.open() as source:
        rows = list(csv.DictReader(source))
    data = {r['parent']: r for r in rows}
    if len(data) != len(rows) or len(data) != 348:
        raise ValueError(f'{path} must contain 348 different parents')
    return data


def integer(table, name, column):
    return int(table[name][column])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('unrestricted',type=Path)
    p.add_argument('through_five',type=Path)
    p.add_argument('through_seven',type=Path)
    p.add_argument('dest',type=Path)
    p.add_argument('--tex-dir',type=Path,help='also write the tables for parquet_c5_h82_branching.tex')
    opts=p.parse_args()
    broad=indexed(opts.unrestricted); five=indexed(opts.through_five); seven=indexed(opts.through_seven)
    family=indexed(OUT/'parquet-c5-h82-regular-branch.csv')
    snub=json.loads((OUT/'parquet-c5-h82-snub-branch.json').read_text())
    witness=snub['square_or_acute_rhombus_at_Q_wedges']
    data=[]
    for number,(parent,row) in enumerate(broad.items(),1):
        exact=bool(int(row['exact_for_filters'])); first=int(row['first_layer_orbits'])
        assert five[parent]['exact_for_filters']==seven[parent]['exact_for_filters']=='1'
        short=integer(five,parent,'orbits_at_least'); mid=integer(seven,parent,'orbits_at_least'); assert short<=mid
        metric=integer(family,parent,'symbolic_Gram_and_lengths_orbits')
        if parent=='TTT TTT TTT TTT TTT':
            # At most one snub-family collar has no wedge. The two families
            # can intersect only on such a collar, independent of word choices.
            metric+=witness['symbolic_direction_gram']-witness['without_wedges']
        direct=int(row['orbits_at_least']); supported=max(direct,metric,mid)
        if exact: assert supported==direct
        data.append({'id':number,'parent':parent,'first_layer_quotients':first,
                     'exact_up_to_5_new_faces':short,'exact_up_to_7_new_faces':mid,
                     'all_sizes_count':supported,'all_sizes_status':'exact' if exact else 'lower bound',
                     'direct_search_orbits_seen_at_least':direct,'positive_length_family_lower_bound':metric,
                     'first_layer_quotients_exhausted':int(row['exhausted_first_layers']),
                     'accepted_search_nodes':int(row['accepted_nodes'])})
    with opts.dest.open('w') as f:
        out=csv.DictWriter(f,fieldnames=list(data[0])); out.writeheader();out.writerows(data)
    if opts.tex_dir:
        directory=opts.tex_dir
        directory.mkdir(parents=True,exist_ok=True)
        exact=sum(r['all_sizes_status']=='exact' for r in data)
        zero=sum(r['all_sizes_status']=='exact' and not r['all_sizes_count'] for r in data)
        total=sum(r['all_sizes_count'] for r in data)
        with (directory/'h82totals.tex').open('w') as f:
            for k,v in [('exactcount',exact),('zerocount',zero),('orbitbound',f'{total:,}')]:
                print(r'\newcommand{' + '\\' + k + '}{' + str(v) + '}', file=f)
        with (directory/'h82rows.tex').open('w') as f:
            for r in data:
                value=f"{r['all_sizes_count']:,}"
                if r['all_sizes_status']!='exact': value=r'$\ge$\,'+value
                print(r['id'],r'\parent{'+r['parent']+'}',r['first_layer_quotients'],
                      f"{r['exact_up_to_5_new_faces']:,}",f"{r['exact_up_to_7_new_faces']:,}",
                      value+r'\\',sep=' & ',file=f)
        with (directory/'h82groups.tex').open('w') as f:
            for q in range(9):
                group=[r for r in data if r['parent'].count('Q')==q]
                exact=sum(r['all_sizes_status']=='exact' for r in group)
                empty=sum(r['all_sizes_status']=='exact' and r['all_sizes_count']==0 for r in group)
                mark='' if exact==len(group) else r'$\ge$\,'
                total=sum(r['all_sizes_count'] for r in group)
                print(q,len(group),empty,mark+f'{total:,}'+r'\\',sep=' & ',file=f)
    print('parents',len(data),'exact',sum(r['all_sizes_status']=='exact' for r in data),
          'exact zero',sum(r['all_sizes_status']=='exact' and r['all_sizes_count']==0 for r in data),
          'marked orbits at least',sum(r['all_sizes_count'] for r in data))

if __name__=='__main__':main()

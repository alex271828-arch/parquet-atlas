"""Survey newly planned pairs directly from face incidence rows."""
import argparse
import json
from pathlib import Path
from plan import compile_pair,export,OUTPUTS


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cases',nargs='*',type=int)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--models',type=Path)
    ap.add_argument('--witness-lifts',type=int,default=5)
    ap.add_argument('--trials',type=int,default=8)
    opts=ap.parse_args()
    rows=(OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl').read_text().splitlines()
    result={}
    for i in opts.cases or range(1,len(rows)+1):
        model,meta=compile_pair(json.loads(rows[i-1])['faces'],witness_lifts=opts.witness_lifts,trials=opts.trials)
        if model and opts.models:
            opts.models.mkdir(parents=True,exist_ok=True)
            (opts.models/f'C{i}.json').write_text(json.dumps(export(model,meta))+'\n')
        result[f'C{i}']={k:v for k,v in meta.items() if k!='labels'}
        print(i, meta.get('seed_edges'),meta.get('closures'),meta.get('height_count'),
              meta.get('algebraic_independence',{}).get('proved'),
              meta.get('can_propagate_all_folds'),round(meta['seconds'],3),flush=True)
        tmp=opts.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(opts.out)

if __name__=='__main__':main()

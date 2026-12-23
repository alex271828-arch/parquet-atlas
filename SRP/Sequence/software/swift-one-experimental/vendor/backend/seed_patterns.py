"""Import construction hints from completed runs; never import proof outcomes."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT/'disk'))
from patterns import remember,recipe
p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path);a=p.parse_args();count=0
for f in sorted(a.results.glob('H*/equations/result.json')):
 try:
  row=json.loads(f.read_text())
  if not row.get('complete') or not row.get('winner'):continue
  plan=json.loads((f.parent/'plans'/(row['winner']+'.json')).read_text())
  if recipe(plan) is not None:remember(plan);count+=1
 except (OSError,ValueError,KeyError,TypeError):continue
print('Imported construction hints from',count,'completed runs (bank retains at most 32).')

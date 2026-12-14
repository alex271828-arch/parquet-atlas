"""Build the human-readable pass-five status and belt tables."""
from pathlib import Path
import subprocess
from parquet_c5_pass import OUT,load

def make():
    d=load(OUT/'parquet-pass-5.json')
    work=OUT.parent/'tmp'/'parquet-c5-report'
    work.mkdir(parents=True,exist_ok=True)
    def texrow(parts):
        return ' & '.join(map(str,parts))+r' \\'
    classes=[]
    for key,title in [('trivalent, no degree five','At least one 3, no 5'),('all degree four','Five 4s'),
            ('trivalent and degree five','Both 3 and 5'),('degree five, no trivalent','At least one 5, no 3')]:
        row=d['by_category'][key]
        classes.append(texrow([title,*(format(row[p],',') for p in ('angular','closing','unfinished','witnessed_types'))]))
    (work/'classes.tex').write_text('\n'.join(classes)+'\n')
    witnessed=[v for v in d['belts'].values() if v['types']]
    def fan(v):return r'\quad'.join(''.join(map(str,w)) for w in v)
    (work/'incidence.tex').write_text('\n'.join(texrow([r['id'],'$'+fan(r['fans'])+'$',format(r['witnesses'],','),
        'Open' if 'open' in r['closure_status'] else 'Complete']) for r in witnessed)+'\n')
    src=Path(__file__).with_name('parquet_c5_pass.tex').resolve()
    manuscript=src.read_text()
    for name in ('classes.tex','incidence.tex'):
        manuscript=manuscript.replace(chr(92)+'input{'+name+'}',(work/name).read_text())
    (work/'parquet-pass-5.tex').write_text(manuscript)
    subprocess.run(['tectonic','--keep-logs','parquet-pass-5.tex'],cwd=work,check=True)
    (OUT/'parquet-pass-5.pdf').write_bytes((work/'parquet-pass-5.pdf').read_bytes())
if __name__=='__main__':make()

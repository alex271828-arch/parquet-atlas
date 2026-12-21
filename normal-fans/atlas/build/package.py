"""Prepare static hosting output, a portable HTML and an offline site ZIP."""
from base64 import b64encode
from pathlib import Path
from shutil import copyfile
import re
from zipfile import ZipFile, ZIP_DEFLATED

root = Path(__file__).resolve().parents[1]
src, dist, output = root/'site', root/'dist', root/'output'
output.mkdir(exist_ok=True)
files = sorted(p for p in src.rglob('*') if p.suffix in {'.html','.css','.svg','.js'})
with ZipFile(output/'parquet-fans-4958.zip','w',compression=ZIP_DEFLATED,compresslevel=9) as z:
    for path in files:
        target = dist/path.relative_to(src)
        target.parent.mkdir(exist_ok=True, parents=True)
        copyfile(path,target)
        z.write(target,Path('parquet-fans-4958')/path.relative_to(src))

page = (src/'index.html').read_text()
page = page.replace('mark.svg','data:image/svg+xml;base64,'+b64encode((src/'mark.svg').read_bytes()).decode())
page = re.sub(r'<link href="style\.css(?:\?v=\d+)?" rel="stylesheet">',lambda _: '<style>'+(src/'style.css').read_text()+'</style>',page)
def inline(match):
    source = (src/match[1].split('?',1)[0]).read_text()
    assert '</script' not in source.lower()
    return '<script>'+source+'</script>'
page = re.sub(r'<script src="([^"]+)"></script>',inline,page)
assert '<script src=' not in page
(output/'parquet-fans-4958.html').write_text(page)
print('Static site',sum(p.stat().st_size for p in files),'bytes')
print('Single file',len(page.encode()),'bytes')
print('ZIP',(output/'parquet-fans-4958.zip').stat().st_size,'bytes')

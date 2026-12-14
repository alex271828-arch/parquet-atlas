"""Build the small B worker, sharing pass Z's closed-interval link arithmetic."""
from pathlib import Path
import subprocess
here=Path(__file__).resolve().parent
z=here.parents[1]/'z_universal/strict'
out=here.parents[2]/'tmp/b-universal/anchorless'
out.mkdir(parents=True,exist_ok=True)
s=(z/'rectangles/collar.cpp').read_text()
(out/'dyadic.hpp').write_text(s[s.index('// Closed dyadic'):s.index('// At a reference polygon')])
s=(z/'growth/sources/narrow.hpp').read_text()
(out/'bounds.hpp').write_text(s[:s.index('int lo(Cells')]+'}\n')
subprocess.run(['c++','-std=c++20','-O3','-I',out,here/'main.cpp','-o',out/'search'],check=True)

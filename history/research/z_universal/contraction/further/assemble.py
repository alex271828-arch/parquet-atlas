"""Assemble a single self-contained AMS-LaTeX proof with PDF bookmarks."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from pypdf import PdfReader, PdfWriter

here = Path(__file__).resolve().parent
root = here.parents[3]
out = root / "output/z-universal/contraction/further"
out.mkdir(parents=True, exist_ok=True)
parts = [
    ("theorem", "The contraction theorem and proof outline"),
    ("limit", "Length interpolation"),
    ("../pp60-all", "The parity argument for 553"),
    ("../F", "Exclusion of 556 and 536"),
    ("../local", "The local rule and reference folds"),
    ("../extension", "The local rule with one 33333"),
    ("A", "Parallelograms at ordinary vertices"),
    ("m", "Pentagon bounds and reduction to a triangle"),
    ("m_cases", "Small folds on trapezoids"),
    ("E3", "Exclusion of 366, 3336 and 5333"),
    ("UZ", "No trapezoid at the exceptional vertex"),
    ("apex", "Propagation around 33333"),
    ("cah", "An exceptional parallelogram"),
    ("GG", "Five triangles and PNPNN"),
    ("pn", "The symmetric pattern PNPPN"),
    ("A11", "Parallelograms after the lower bound"),
    ("short", "Short bases facing acute sectors"),
    ("HHfull", "A short base on a pentagon"),
    ("bases", "Both bases on pentagons"),
    ("../rectangles", "The rectangle belt and caps"),
]
writer = PdfWriter()
for source, title in parts:
    if source == "limit":
        old = (here.parent / "main.tex").read_text()
        tex = (
            old[: old.index(r"\title")]
            + r"""\title{The limiting polytope}
\date{}
\begin{document}
\ifdefined\startpage\setcounter{page}{\startpage}\fi
\maketitle
"""
            + old[
                old.index("For any consistent choice") : old.index(
                    r"\begin{lemma}\label{match}"
                )
            ]
            + r"\end{document}"
        )
    else:
        tex = (here / (source + ".tex")).read_text()
    name = Path(source).name
    start = len(writer.pages) + 1
    with TemporaryDirectory() as work:
        part = Path(work) / (name + ".tex")
        part.write_text(r"\def\startpage{" + str(start) + "}\n" + tex)
        run(["tectonic", "--outdir", str(out), str(part)], check=True)
    reader = PdfReader(out / (name + ".pdf"))
    writer.append(reader, outline_item=title, import_outline=False)
    print(start, name, [len(p.extract_text()) for p in reader.pages])
writer.add_metadata(
    {"/Title": "The contraction theorem for pass Z. Eleven and twelve pentagons"}
)
target = root / "output/pdf/pass-z-contraction-theorem.pdf"
target.parent.mkdir(parents=True, exist_ok=True)
writer.write(target)
check = PdfReader(target)
assert len(check.pages) == len(writer.pages)
assert len(check.outline) == len(parts)
print("Saved", target, len(check.pages), "pages")

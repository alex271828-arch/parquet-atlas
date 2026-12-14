"""Build the complete proof note from the eight AMS-LaTeX sections."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from pypdf import PdfReader, PdfWriter

root = Path(__file__).resolve().parents[3]
out = root / "output/z-universal/contraction"
out.mkdir(parents=True, exist_ok=True)
parts = [
    ("main", "Contraction and the pentagon calculation"),
    ("pp60-all", "The exceptional star 553"),
    ("F", "Exclusion of 556 and 536"),
    ("local", "The local contraction criterion"),
    ("covered", "The exceptional star 5333"),
    ("exceptional", "Exclusion of 366 and 3336"),
    ("extension", "The exceptional star 33333"),
    ("rectangles", "The belt of ten rectangles and its caps"),
]
writer = PdfWriter()
for source, title in parts:
    tex = Path(__file__).with_name(source + ".tex").read_text()
    with TemporaryDirectory() as work:
        part = Path(work) / (source + ".tex")
        part.write_text(r"\def\startpage{" + str(len(writer.pages) + 1) + "}\n" + tex)
        run(["tectonic", "--outdir", str(out), str(part)], check=True)
    reader = PdfReader(out / (source + ".pdf"))
    writer.append(reader, outline_item=title, import_outline=False)
    print(source, len(reader.pages), [len(p.extract_text()) for p in reader.pages])
writer.add_metadata(
    {"/Title": "Pass Z. Contracting the trapezoids with eleven or twelve pentagons"}
)
target = root / "output/pdf/pass-z-contraction-proof.pdf"
target.parent.mkdir(parents=True, exist_ok=True)
writer.write(target)
check = PdfReader(target)
assert len(check.pages) == len(writer.pages)
assert len(check.outline) == len(parts)
print("Saved", target, len(check.pages), "pages")

"""Collect the five AMS-LaTeX papers and verify internal link destinations."""
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.constants import PageLabelStyle
from pypdf.generic import NameObject

folder = Path(__file__).resolve().parents[3] / "output/pdf"
sections = [
    ("conjecture-i", "Eight pentagons force equality, with the sharp example", "I"),
    ("no-h", "Excluding 3356 and the reduction theorem", "H"),
    ("contraction-theorem", "The contraction theorem with eleven and twelve pentagons", "C"),
    ("mixed-fold-lemma", "The mixed fold lemma", "M"),
    ("apex-rigidity", "Apex rigidity and the four sources", "A"),
]
out = PdfWriter()
out.add_metadata({"/Title": "Pass Z. The pentagon threshold and the equality case"})
out.page_mode = "/UseOutlines"
expected = []
for file, title, prefix in sections:
    src = PdfReader(folder / f"pass-z-{file}.pdf")
    start = len(out.pages)
    # Resolve each named link in its own source before combining files that
    # reuse the same LaTeX names. Retain each paper's printed page numbers.
    dest = src.named_destinations
    for i, page in enumerate(src.pages):
        for ref in page.get("/Annots", []):
            act = ref.get_object().get("/A", {})
            if act.get("/S") == "/GoTo" and isinstance(act["/D"], str):
                point = dest[act["/D"]]
                expected.append((start+i, start+src.get_destination_page_number(point)))
                act[NameObject("/D")] = point.dest_array
    out.append(src, title)
    out.set_page_label(start, len(out.pages)-1, PageLabelStyle.DECIMAL, prefix+"-", 1)
output = folder / "pass-z-pentagon-proofs.pdf"
out.write(output)
check = PdfReader(output)
assert len(check.pages) == len(out.pages)
found = []
for i, page in enumerate(check.pages):
    for ref in page.get("/Annots", []):
        act = ref.get_object().get("/A", {})
        if act.get("/S") == "/GoTo":
            dest = act["/D"]
            target = (check.get_destination_page_number(check.named_destinations[dest])
                      if isinstance(dest, str) else check.get_page_number(dest[0].get_object()))
            found.append((i, target))
assert found == expected, (found[:5], expected[:5])
print(output.name, len(check.pages), "pages,", len(found), "internal links checked")

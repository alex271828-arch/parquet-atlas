"""Typeset the five notes and assemble their reading copy.

Run from any directory. This optional publishing tool uses Tectonic,
numpy, reportlab and pypdf 6. The Atlas is used only for cover artwork.
"""

from pathlib import Path
import subprocess
import tempfile
import sys
import json
from io import BytesIO
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter
from pypdf.annotations import Link

PAPER = Path(__file__).resolve().parent
ROOT = PAPER.parent


def build(D, out):
    atlas = ROOT / "atlas/site/prisms-data.js"
    if not atlas.is_file():
        sys.exit("Missing Atlas cover data. From the repository root run git submodule update --init -- atlas/site")
    for article in [
        PAPER / "cover.tex",
        *(
            ROOT / "proof" / f
            for f in ("census.tex", "early.tex", "large.tex", "pass-b.tex", "lemmas.tex")
        ),
    ]:
        subprocess.run(["tectonic", "-X", "compile", "--outdir", str(D), str(article)], check=True)
    raw = atlas.read_text(encoding="utf-8")
    body = json.loads(raw.split("=", 1)[-1].strip().removesuffix(";"))["types"][5]
    assert body["seed"] == "F" and body["kind"] == 1
    vs = np.array(body["vertices"])

    def unit(x):
        return x / np.linalg.norm(x)

    eye = unit(np.array([0.235, -0.970, 0.845]))
    right = unit(np.cross([0, 0, 1], eye))
    up = unit(np.cross(eye, right))
    uv = vs @ np.array([right, up]).T
    uv = (uv - 0.5 * (np.max(uv, 0) + np.min(uv, 0))) * min(
        np.array([202, 144]) / np.ptp(uv, axis=0)
    ) + [434, 614]
    surf = []
    for ring, word in zip(body["faces"], body["angles"]):
        a, b, c = vs[ring[:3]]
        n = unit(np.cross(b - a, c - a))
        if (np.mean(vs, 0) - a) @ n > 0:
            n = -n
        if eye @ n < 1e-7:
            continue
        if len(word) == 9:
            color = "#BCE7DF"
        elif len(word) == 4 and word[0] == 4:
            color = ("#296C83" if n @ right > 0 else "#308F97") if n @ eye < 0.75 else "#52B2B0"
        else:
            color = "#F4C883" if n @ up > 0.4 else "#E89A62" if n @ right < 0 else "#C85B40"
        surf.append((ring, color))
    buf = BytesIO()
    cv = Canvas(buf, pagesize=(612, 792), invariant=1)
    cv.setLineJoin(1)
    cv.setLineWidth(0.88)
    cv.setStrokeColor(HexColor("#143A55"))
    for ring, color in surf:
        cv.setFillColor(HexColor(color))
        path = cv.beginPath()
        for j, v in enumerate(ring):
            (path.moveTo if not j else path.lineTo)(*uv[v])
        path.close()
        cv.drawPath(path, stroke=1, fill=1)
    cv.setFillColor(HexColor("#455F73"))
    cv.setFont("Helvetica", 8.75)
    cv.drawCentredString(434, 528, "A prism with two capped walls from pass F")
    cv.showPage()
    cv.save()
    w = PdfWriter()
    cover = PdfReader(D / "cover.pdf").pages[0]
    cover.merge_page(PdfReader(buf).pages[0])
    w.add_page(cover)
    w.add_outline_item("Contents", 0)
    sections = [
        ("census", "I. The enumeration and its verification"),
        ("early", "II. Prism and slab constructions"),
        ("large", "III. Reduction at the large constant faces"),
        ("pass-b", "IV. Testing pass B from the face words"),
        ("lemmas", "V. The five-word angular-base search"),
    ]
    for j, (name, title) in enumerate(sections):
        start = len(w.pages)
        assert start == [1, 5, 21, 26, 33][j]
        rd = PdfReader(D / (name + ".pdf"))
        w.append(rd, import_outline=False)
        w.add_outline_item(title, start)
        y = 472 - 21.7 * j
        w.add_annotation(0, Link(rect=(70, y - 10, 542, y + 10), target_page_index=start))
    w.add_metadata(
        {
            "/Title": "Parquet polyhedra. The finite census",
            "/Subject": "The computational proof and its geometric inputs",
        }
    )
    w.write(out)
    rd = PdfReader(out)
    assert len(rd.pages) == 41 and len(rd.pages[0].get("/Annots")) == 5
    print(out, len(rd.pages), len(rd.outline))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Supply a new output PDF path")
    dst = Path(sys.argv[1])
    if dst.exists() or dst.is_symlink():
        raise SystemExit("Please choose an unused output path")
    with tempfile.TemporaryDirectory() as work:
        build(Path(work), dst)

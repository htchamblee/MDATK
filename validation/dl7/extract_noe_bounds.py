"""The DL7 NOE bounds, read off the vector drawing of Figures S12 and S13 of the Supporting Information of Bao, Xu &
Huang, J. Chem. Theory Comput. 2026 (doi:10.1021/acs.jctc.6c01864), and the NMR chi ranges of Figure S14.

The figures plot each NOE pair's bounds as a grey bar on a distance axis (Angstrom).  They are vector drawings, so the
bars' end points are exact page coordinates: each DL7 panel's axis is calibrated on its own tick lines (2 to 6 A),
each bar is matched to the pair label below it (every label sits the same distance from its bar), and the bounds are
rounded to 0.01 A.  The three DL7 panels (CHARMM36 in S12, OL21 and OL24 in S13; drawn at two scales) must give the
same bounds, or nothing is written.  The bounds are those of Blommers, Tondelli & Garbesi, Biochemistry 1994, 33,
7886, as the paper plots them.  Figure S14's dashed lines give the NMR chi ranges of t4 and of G3 / G5 (to 0.1 deg).

Usage: python3 extract_noe_bounds.py SI_PDF [OUT_CSV]   (needs PyMuPDF: pip install pymupdf)
"""

import csv
import re
import sys

import pymupdf

GRAY = (0.549, 0.549, 0.549)
BLACK = (0.0, 0.0, 0.0)
# label residue -> residue number in DL7: d(G1 C2 G3 t4 G5 C6 G7) . d(C8 G9 C10 A11 C12 G13 C14)
ATOMS = {"CH3": "H71 H72 H73"}  # the thymine methyl: its three protons


def col(d):
    return tuple(round(c, 3) for c in d["color"]) if d.get("color") else None


def pts(d):
    return [q for it in d["items"] if it[0] == "l" for q in (it[1], it[2])]


def find_page(doc, caption):
    for k, page in enumerate(doc):
        if caption in page.get_text():
            return k
    raise SystemExit(f"{caption} not found")


def panels(page):
    """{title: (top, bottom)} of the DL7 panels of a page: from a panel's title down to the next panel's."""
    titles = sorted((s["bbox"][1], s["text"].strip()) for b in page.get_text("dict")["blocks"]
                    for line in b.get("lines", []) for s in line["spans"]
                    if s["text"].strip().split(" ")[0] in ("1FV7", "DL7", "1FV8") and len(s["text"].split()) == 2)
    return {title: (y - 5, titles[k + 1][0] - 5 if k + 1 < len(titles) else y + 400)
            for k, (y, title) in enumerate(titles) if title.startswith("DL7")}


def bounds(page, top, bottom):
    dr = page.get_drawings()
    labels, tops = [], []
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for s in line["spans"]:
                t = s["text"].strip()
                y = (s["bbox"][1] + s["bbox"][3]) / 2
                pair = re.fullmatch(r"[GCATgcat]\d+\S+-[GCATgcat]\d+\S+", t)
                if line["dir"] == (0.0, -1.0) and pair and top < y < bottom:
                    labels.append(((s["bbox"][0] + s["bbox"][2]) / 2, t))
                    tops.append(s["bbox"][1])
    labels.sort()
    band = min(tops)  # the pair labels sit just below the axes
    left = labels[0][0]
    ticks = sorted({round(q.y, 3) for d in dr if col(d) == BLACK for q in pts(d) if top < q.y < band})
    values = {}
    for w in page.get_text("words"):
        if re.fullmatch(r"\d", w[4]) and top < w[1] < band and w[2] < left:
            yc = (w[1] + w[3]) / 2
            y = min(ticks, key=lambda t: abs(t - yc))
            if abs(y - yc) < 2:
                values[y] = int(w[4])
    (ya, va), (yb, vb) = sorted(values.items())[-1], sorted(values.items())[0]
    per = (ya - yb) / (vb - va)
    widths = sorted({round(d["width"], 3) for d in dr if col(d) == GRAY and d["width"]})
    thick = (widths[0] + widths[-1]) / 2  # the bars are the thick grey lines (the caps are thin)
    bars = [(sum(q.x for q in pts(d)) / len(pts(d)), min(q.y for q in pts(d)), max(q.y for q in pts(d)))
            for d in dr if col(d) == GRAY and d["width"] > thick and top < min(q.y for q in pts(d)) < band]
    out, offsets = [], set()
    for x, label in labels:
        bx, y_hi, y_lo = min(bars, key=lambda g: abs(g[0] - x))
        offsets.add(round(x - bx, 2))
        out.append((label, round(va + (ya - y_lo) / per, 2), round(va + (ya - y_hi) / per, 2)))
    if len(offsets) != 1:
        raise SystemExit(f"bars and labels do not line up ({sorted(offsets)})")
    return out


def chi_ranges(page):
    """The dashed vertical lines of Figure S14 in degrees: [(left panel lines), (right panel lines)]."""
    dr = page.get_drawings()
    lines = sorted(round(pts(d)[0].x, 3) for d in dr if col(d) == BLACK and d.get("dashes") not in (None, "[] 0")
                   and pts(d) and abs(pts(d)[0].x - pts(d)[-1].x) < 0.01 and abs(pts(d)[0].y - pts(d)[-1].y) > 20)
    words = sorted(((w[0] + w[2]) / 2, int(w[4])) for w in page.get_text("words")
                   if re.fullmatch(r"\d{1,3}", w[4]) and int(w[4]) % 50 == 0)
    zeros = [x for x, v in words if v == 0]
    out = []
    for k, x0 in enumerate(zeros):
        x50 = next(x for x, v in words if v == 50 and x > x0)
        mine = [x for x in lines if x0 <= x < (zeros[k + 1] if k + 1 < len(zeros) else 1e9)]
        out.append(tuple(round((x - x0) / (x50 - x0) * 50, 1) for x in mine))
    return out


def atoms(token):
    """'G3H1'' -> (3, 'H1''), 't4CH3' -> (4, 'H71 H72 H73')."""
    m = re.fullmatch(r"([GCATgcat])(\d+)(.+)", token)
    res, name = int(m.group(2)), m.group(3)
    return res, ATOMS.get(name, name)


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    doc = pymupdf.open(argv[0])
    found = {}
    for caption in ("Figure S12", "Figure S13"):
        page = doc[find_page(doc, caption)]
        for title, (top, bottom) in panels(page).items():
            found[title] = bounds(page, top, bottom)
    ref = found["DL7 CHARMM36"]
    for title, rows in found.items():
        if rows != ref:
            raise SystemExit(f"{title} gives other bounds than DL7 CHARMM36: nothing written")
    chi = chi_ranges(doc[find_page(doc, "Figure S14")])
    print(f"{len(ref)} DL7 NOE pairs, the same in {', '.join(found)}; NMR chi: t4 {chi[0]}, G3 / G5 {chi[1]}")
    out = argv[1] if len(argv) > 1 else "dl7_noe_bounds.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pair", "res1", "atoms1", "res2", "atoms2", "lower", "upper"])
        for label, lo, hi in ref:
            a, b = label.split("-")
            (r1, a1), (r2, a2) = atoms(a), atoms(b)
            w.writerow([label, r1, a1, r2, a2, f"{lo:.2f}", f"{hi:.2f}"])
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

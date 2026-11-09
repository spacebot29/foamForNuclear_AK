"""
Extract the participant curves of TECDOC-1674 Figs 9.17-9.21 (CRP-6 cases 9-13)
directly from the vector graphics of the PDF.

Each figure page holds three Excel charts sharing the burnup axis: failure
fraction (log axis), total gas pressure and SiC tangential stress. For every
chart the script finds the plot frame, the tick labels (axis range), the legend
(colour swatch -> participant) and the coloured polylines, and writes them in
data units.

Requires PyMuPDF (not in the foamForNuclear venv). The PDF is not in the
repository (IAEA-TECDOC-1674, TE_1674_CD_web.pdf).

Usage
-----
    python extractPDFPlotData.py TE_1674_CD_web.pdf [outdir]

Writes case_<n>_<quantity>.csv with columns series, burnup_FIMA, value
(quantity: failure_fraction [-], gas_pressure [MPa], SiC_tangential_stress [MPa]).
"""

import csv
import math
import re
import sys
from pathlib import Path

import pymupdf

# PDF page index (0-based) of each figure and its burnup axis range (% FIMA)
PAGES = {"9": 536, "10": 537, "11": 538, "12": 539, "13": 540}
XRANGE = {"9": (0, 5), "10": (0, 10), "11": (0, 15), "12": (0, 90), "13": (0, 20)}

# Chart title (as printed) -> output quantity
TITLES = {
    "Particle Failure Fraction": "failure_fraction",
    "Total Gas Pressure": "gas_pressure",
    "SiC Stress": "SiC_tangential_stress",
}


def _number(text):
    t = text.replace(" ", "").replace("−", "-")
    try:
        return float(t)
    except ValueError:
        return None


def _colour(c):
    return tuple(round(v, 3) for v in c) if c else None


def _spans(page):
    out = []
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for s in line["spans"]:
                if s["text"].strip():
                    out.append((pymupdf.Rect(s["bbox"]), s["text"].strip()))
    return out


def _frames(drawings):
    """Candidate plot frames: black outlines or white fills, both rectangles
    larger than 250 x 100 pt (Excel draws the plot area either way)."""
    frames = []
    for d in drawings:
        r = d["rect"]
        outline = (d["type"] == "s" and _colour(d.get("color")) == (0, 0, 0))
        fill = (d["type"] == "f" and _colour(d.get("fill")) == (1, 1, 1))
        if ((outline or fill) and r.width > 250 and r.height > 100
                and any(it[0] in ("qu", "re") for it in d["items"])):
            frames.append(pymupdf.Rect(r))
    return frames


def _axis_map(ticks, lo_px, hi_px, log):
    """Linear map from page coordinate to data: first tick at lo_px, last at hi_px."""
    v0, v1 = ticks[0], ticks[-1]
    if log:
        v0, v1 = math.log10(v0), math.log10(v1)

    def f(p):
        v = v0 + (p - lo_px)/(hi_px - lo_px)*(v1 - v0)
        return 10**v if log else v
    return f


def _fit_map(px, values, log):
    """Least-squares linear (or log-linear) map from page coordinate to data."""
    v = [math.log10(x) for x in values] if log else list(values)
    n = len(px)
    mp, mv = sum(px)/n, sum(v)/n
    a = (sum((p - mp)*(w - mv) for p, w in zip(px, v))
         / sum((p - mp)**2 for p in px))
    res = max(abs(mv + a*(p - mp) - w) for p, w in zip(px, v))
    span = max(v) - min(v)
    if res > 0.01*span:
        print(f"  warning: tick label fit residual {res:g} of {span:g}")

    def f(p):
        w = mv + a*(p - mp)
        return 10**w if log else w
    return f


def extract_page(page, xrange):
    drawings = page.get_drawings()
    spans = _spans(page)
    frames = _frames(drawings)

    charts = {}
    for r, t in spans:
        title = TITLES.get(" ".join(t.split()))
        if title is None:
            continue
        fr = min((f for f in frames if f.contains(r)), key=lambda f: f.get_area())

        log = title == "failure_fraction"

        # y map: least-squares line through the tick label centres (the axis
        # may end above the last labelled tick)
        yt = [((r.y0 + r.y1)/2, _number(t)) for r, t in spans
              if fr.x0 - 40 < r.x0 and r.x1 <= fr.x0 + 1
              and fr.y0 - 6 < (r.y0 + r.y1)/2 < fr.y1 + 6
              and _number(t) is not None]
        fy = _fit_map([c for c, _ in yt], [v for _, v in yt], log)
        yt = sorted(v for _, v in yt)
        fx = _axis_map(xrange, fr.x0, fr.x1, False)

        # Legend box: black-stroked, white-filled rectangle overlapping the frame
        legend = max(
            (pymupdf.Rect(d["rect"]) for d in drawings
             if d["type"] == "fs" and _colour(d.get("fill")) == (1, 1, 1)
             and fr.intersects(d["rect"])),
            key=lambda b: (b & fr).get_area())

        swatches = {}
        for d in drawings:
            c = _colour(d.get("color"))
            r = d["rect"]
            if (c and c != (0, 0, 0) and len(d["items"]) == 1 and r.height < 1
                    and legend.x0 <= r.x0 and r.x1 <= legend.x1
                    and legend.y0 <= r.y0 and r.y1 <= legend.y1):
                y = (r.y0 + r.y1)/2
                label = min(
                    ((abs((s.y0 + s.y1)/2 - y), t) for s, t in spans
                     if legend.contains(s) and s.x0 > r.x1 - 1),
                    default=(None, None))[1]
                if c in swatches and swatches[c] != label:
                    print(f"  warning: colour {c} used for {swatches[c]} and {label}")
                swatches[c] = label

        series = {}
        for d in drawings:
            c = _colour(d.get("color"))
            r = d["rect"]
            # Coordinate tests: horizontal dashes have empty (zero-height) rects
            inside_legend = (legend.x0 <= r.x0 and r.x1 <= legend.x1
                             and legend.y0 <= r.y0 and r.y1 <= legend.y1)
            overlaps_frame = (r.x0 <= fr.x1 and fr.x0 <= r.x1
                              and r.y0 <= fr.y1 and fr.y0 <= r.y1)
            if c not in swatches or inside_legend or not overlaps_frame:
                continue

            ends = [p for it in d["items"] if it[0] in ("l", "c")
                    for p in (it[1], it[-1])]

            # Paths of a neighbouring chart run on below its frame (hidden by a
            # clip path): keep a path only if most of its points are in this frame
            inside = sum(fr.x0 - 0.5 <= p.x <= fr.x1 + 0.5
                         and fr.y0 - 0.5 <= p.y <= fr.y1 + 0.5 for p in ends)
            if 2*inside <= len(ends):
                continue

            pts = series.setdefault(swatches[c], [])
            for p in ends:
                if (not (fr.x0 - 0.5 <= p.x <= fr.x1 + 0.5
                         and fr.y0 - 0.5 <= p.y <= fr.y1 + 0.5)
                        or (legend.x0 < p.x < legend.x1
                            and legend.y0 < p.y < legend.y1)):
                    continue
                q = (fx(p.x), fy(p.y))
                if not pts or q != pts[-1]:
                    pts.append(q)

        charts[title] = series
        print(f"  {title}: y {yt[0]}..{yt[-1]}{' log' if log else ''}, "
              + ", ".join(f"{k} {len(v)}" for k, v in series.items()))
    return charts


def main(pdf, outdir="."):
    doc = pymupdf.open(pdf)
    outdir = Path(outdir)
    for case, pno in PAGES.items():
        print(f"case {case} (page {pno + 1})")
        for quantity, series in extract_page(doc[pno], XRANGE[case]).items():
            with open(outdir/f"case_{case}_{quantity}.csv", "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["series", "burnup_FIMA", "value"])
                for name, pts in series.items():
                    for x, y in pts:
                        w.writerow([name, f"{x:.5g}", f"{y:.6g}"])


if __name__ == "__main__":
    main(*sys.argv[1:])

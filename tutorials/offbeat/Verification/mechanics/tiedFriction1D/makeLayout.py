#!/usr/bin/env python3
"""
Writes layout.svg of the tied-friction verification cases: the 1.5D rod
(half section r-z) with its slices, loads and boundary conditions, a text box
with the case data and a sketch of the expected friction force profile.

    python3 makeLayout.py            # rewrites the layout.svg of every case
"""

import os

FUEL = "#e6c97a"
CLAD = "#8fb3d9"
PLUG = "#999999"


def arrow(x1, y1, x2, y2, color="#333", w=1.2, head=True):
    """Line with a filled triangular head at (x2, y2)."""
    import math
    out = '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="%s" stroke-width="%g"/>\n' % (
        x1, y1, x2, y2, color, w)
    if head:
        a = math.atan2(y2 - y1, x2 - x1)
        L, W = 9, 3.5
        p = [(x2, y2),
             (x2 - L*math.cos(a) + W*math.sin(a), y2 - L*math.sin(a) - W*math.cos(a)),
             (x2 - L*math.cos(a) - W*math.sin(a), y2 - L*math.sin(a) + W*math.cos(a))]
        out += '<polygon points="%s" fill="%s"/>\n' % (
            " ".join("%g,%g" % q for q in p), color)
    return out


def text(x, y, t, size=13, anchor="start", color="#222", weight="normal"):
    return '<text x="%g" y="%g" font-size="%g" text-anchor="%s" fill="%s" font-weight="%s">%s</text>\n' % (
        x, y, size, anchor, color, weight, t)


def profile(kind, x0, y0, w, h):
    """Small T(z) sketch; z up, T (negative) to the left."""
    s = '<rect x="%g" y="%g" width="%g" height="%g" fill="none" stroke="#999"/>\n' % (x0, y0, w, h)
    s += arrow(x0 + w, y0 + h, x0 + w, y0 - 4, "#555", 1)
    s += text(x0 + w + 6, y0 + 8, "z", 12)
    s += text(x0 + w/2, y0 + h + 16, "friction force T at the slice centres", 12, "middle")
    s += text(x0 + 4, y0 + h - 4, "stick value S", 11, "start", "#a00")
    s += text(x0 + w - 12, y0 + 8, "0", 11, "end", "#555")
    if kind == "stick":
        s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + 6, y0 + h - 10, x0 + 6, y0 + 8)
    elif kind == "ramp":
        s += '<polyline points="%g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 3, y0 + 8, x0 + 6, y0 + 0.45*h, x0 + 6, y0 + h - 10)
        s += text(x0 + w/2, y0 + 22, "slip zone (T = q (L - z))", 11, "middle", "#555")
    elif kind == "masing":
        # after heating (solid) and after cooling back (dashed): reverse slip
        # zone at the top, the old ramp below it, the stuck part back to 0
        s += '<polyline points="%g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 60, y0 + 8, x0 + 6, y0 + 0.62*h, x0 + 6, y0 + h - 10)
        s += '<polyline points="%g,%g %g,%g %g,%g %g,%g" fill="none" stroke="#06a" stroke-width="2.5" stroke-dasharray="6,3"/>\n' % (
            x0 + w - 60, y0 + 8, x0 + w - 3, y0 + 0.31*h, x0 + w - 60, y0 + 0.62*h,
            x0 + w - 60, y0 + h - 10)
        s += text(x0 + 0.42*w, y0 + 0.30*h, "heated", 11, "middle", "#a00")
        s += text(x0 + w - 66, y0 + 0.80*h, "cooled back", 11, "end", "#06a")
        s = s.replace('font-size="11" text-anchor="end" fill="#555" font-weight="normal">0<',
                      'font-size="11" text-anchor="end" fill="#555" font-weight="normal"><')
        s += text(x0 + w - 60, y0 + h + 2, "0", 11, "middle", "#555")
    elif kind == "contactBottom":
        s += '<polyline points="%g,%g %g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 3, y0 + 8, x0 + w - 3, y0 + 0.5*h, x0 + 6, y0 + 0.85*h, x0 + 6, y0 + h - 10)
        s += text(x0 + w - 10, y0 + 0.3*h, "gap open: T = 0", 11, "end", "#555")
        s += text(x0 + 0.45*w, y0 + 0.62*h, "slip", 11, "middle", "#555")
    elif kind == "noTension":
        s = s.replace(">stick value S<", "><")
        s += '<polyline points="%g,%g %g,%g %g,%g %g,%g" fill="none" stroke="#06a" stroke-width="2" stroke-dasharray="6,3"/>\n' % (
            x0 + w - 60, y0 + 8, x0 + w - 3, y0 + 0.31*h, x0 + w - 60, y0 + 0.62*h,
            x0 + w - 60, y0 + h - 10)
        s += '<polyline points="%g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 58, y0 + 8, x0 + w - 58, y0 + 0.62*h, x0 + w - 58, y0 + h - 10)
        s += text(x0 + w - 66, y0 + 0.45*h, "no tension: T &lt;= gas load", 11, "end", "#a00")
        s += text(x0 + w - 66, y0 + 0.80*h, "with tension (dashed)", 11, "end", "#06a")
        s = s.replace('font-size="11" text-anchor="end" fill="#555" font-weight="normal">0<',
                      'font-size="11" text-anchor="end" fill="#555" font-weight="normal"><')
        s += text(x0 + w - 60, y0 + h + 2, "0", 11, "middle", "#555")
    elif kind == "openBottom":
        # T > 0 (fuel pulled up): zero on the left here
        s = s.replace(">stick value S<", "><")
        s = s.replace('font-size="11" text-anchor="end" fill="#555" font-weight="normal">0<',
                      'font-size="11" text-anchor="end" fill="#555" font-weight="normal"><')
        s += text(x0 + 6, y0 + h + 2, "0", 11, "middle", "#555")
        s += '<polyline points="%g,%g %g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + 6, y0 + 8, x0 + 6, y0 + 0.25*h, x0 + w - 40, y0 + 0.5*h, x0 + w - 40, y0 + h - 10)
        s += text(x0 + 14, y0 + 0.18*h, "stuck: T = 0", 11, "start", "#555")
        s += text(x0 + 0.42*w, y0 + 0.47*h, "slip", 11, "middle", "#555")
        s += text(x0 + w - 48, y0 + 0.78*h, "gap open: T constant", 11, "end", "#555")
    elif kind == "mismatchStep":
        s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#999" stroke-dasharray="4,3"/>\n' % (
            x0, y0 + 0.5*h, x0 + w, y0 + 0.5*h)
        s += '<polyline points="%g,%g %g,%g %g,%g %g,%g" fill="none" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 3, y0 + 8, x0 + w - 3, y0 + 0.32*h, x0 + 6, y0 + 0.68*h, x0 + 6, y0 + h - 10)
        s += text(x0 + w - 10, y0 + 0.22*h, "stuck: T = 0", 11, "end", "#555")
        s += text(x0 + 0.30*w, y0 + 0.40*h, "slip around the step", 11, "middle", "#555")
        s += text(x0 + w - 10, y0 + 0.5*h - 4, "step", 11, "end", "#999")
    elif kind == "zero":
        s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#a00" stroke-width="2.5"/>\n' % (
            x0 + w - 3, y0 + h - 10, x0 + w - 3, y0 + 8)
        s = s.replace("stick value S", "T = 0")
    return s


def layout(path, title, data, kind, spring=False, openTop=False, openBottom=False):
    N = 10
    top, bot = 70, 400
    ax, fr, cl0, cl1 = 200, 320, 324, 354

    s = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 540" '
         'font-family="Helvetica, Arial, sans-serif">\n'
         ''
         '<rect width="900" height="540" fill="white"/>\n')
    s += text(450, 28, title, 18, "middle", "#000", "bold")

    # fuel (upper half narrower where the gap stays open), clad, plug
    mid = 0.5*(top + bot)
    if openTop:
        s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (ax, top, fr - ax - 12, mid - top, FUEL)
        s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (ax, mid, fr - ax, bot - mid, FUEL)
        s += text(fr - 16, top + 0.25*(bot - top), "gap open", 11, "end", "#a00")
        s += text(fr - 16, top + 0.25*(bot - top) + 14, "fuel 443 K", 11, "end", "#a00")
        s += text(fr - 4, mid + 0.25*(bot - top), "contact", 11, "end", "#a00")
        s += text(fr - 4, mid + 0.25*(bot - top) + 14, "fuel 593 K", 11, "end", "#a00")
    elif openBottom:
        s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (ax, top, fr - ax, mid - top, FUEL)
        s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (ax, mid, fr - ax - 12, bot - mid, FUEL)
        s += text(fr - 4, top + 0.25*(bot - top), "contact", 11, "end", "#a00")
        s += text(fr - 4, top + 0.25*(bot - top) + 14, "fuel, clad 443 K", 11, "end", "#a00")
        s += text(fr - 16, mid + 0.25*(bot - top), "gap open", 11, "end", "#a00")
        s += text(fr - 16, mid + 0.25*(bot - top) + 14, "fuel 293 K", 11, "end", "#a00")
        s += text(fr - 16, mid + 0.25*(bot - top) + 28, "clad 443-593 K", 11, "end", "#a00")
    else:
        s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (ax, top, fr - ax, bot - top, FUEL)
    s += '<rect x="%g" y="%g" width="%g" height="%g" fill="%s" stroke="#333"/>\n' % (cl0, top, cl1 - cl0, bot - top, CLAD)
    s += '<rect x="%g" y="%g" width="%g" height="30" fill="#c4c4c4" stroke="#333"/>\n' % (ax, bot, cl1 - ax)
    s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#333" stroke-dasharray="10,3,2,3"/>\n' % (ax, top - 14, ax, bot + 30)
    s += text(ax - 8, top - 18, "axis", 12, "end")

    # slices
    h = (bot - top)/N
    for i in range(1, N):
        y = top + i*h
        s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#555" stroke-dasharray="4,3"/>\n' % (ax, y, cl1, y)
    s += text(ax - 8, top + 0.5*h + 4, "slice N (top)", 12, "end")
    s += text(ax - 8, bot - 0.5*h + 4, "slice 1 (bottom)", 12, "end")
    s += text(0.5*(ax + fr) - (20 if openTop or openBottom else 0), 0.5*(top + bot) - (25 if openTop or openBottom else 0), "fuel", 14, "middle")

    # spring between the fuel top and the clad (preload)
    if spring:
        xs = 0.5*(ax + fr)
        pts = [(xs, top)] + [(xs + (8 if i % 2 else -8), top - 2 - 3*i) for i in range(1, 7)] + [(xs, top - 24)]
        s += '<polyline points="%s" fill="none" stroke="#333" stroke-width="1.5"/>\n' % " ".join("%g,%g" % q for q in pts)
        s += '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#333" stroke-width="2"/>\n' % (xs - 20, top - 24, cl1, top - 24)
        s += text(xs + 16, top - 8, "spring %s" % spring, 12, "start", "#333")
    s += text(cl0 + 15, 0.5*(top + bot) - 20, "clad", 12, "middle")
    s += text(ax + 8, bot + 20, "bottom plug (anchored)", 12)

    # coolant pressure (radial)
    for i in range(1, N, 2):
        y = top + i*h
        s += arrow(cl1 + 62, y, cl1 + 4, y, "#06a", 1.4)
    s += text(cl1 + 33, top - 8, "p_cool", 13, "middle", "#06a")

    # dimensions
    s += arrow(ax - 110, bot, ax - 110, top, "#333", 1)
    s += arrow(ax - 110, top, ax - 110, bot, "#333", 1)
    s += text(ax - 116, 0.5*(top + bot), "H = 100 mm", 12, "end")
    s += arrow(ax, bot + 52, fr, bot + 52, "#333", 1) + arrow(fr, bot + 52, ax, bot + 52, "#333", 1)
    s += text(0.5*(ax + fr), bot + 68, "R_f = 4.1 mm", 12, "middle")
    s += arrow(ax, bot + 82, cl1, bot + 82, "#333", 1) + arrow(cl1, bot + 82, ax, bot + 82, "#333", 1)
    s += text(0.5*(ax + cl1), bot + 98, "R_co = 4.75 mm (clad inner radius 4.101 mm)", 12, "middle")
    s += text(40, 520, "wedge mesh (0.25 deg), axial strain uniform in each slice (modifiedPlaneStrain)", 12)

    # data box
    x0 = 520
    s += '<rect x="%g" y="52" width="370" height="%g" fill="#f6f6f6" stroke="#bbb"/>\n' % (x0 - 10, 18*len(data) + 16)
    for i, line in enumerate(data):
        s += text(x0, 72 + 18*i, line, 13)

    s += profile(kind, 530, 340, 320, 130)
    s += "</svg>\n"

    with open(path, "w") as f:
        f.write(s)


MATERIALS = [
    "Fuel UO2: E = 200 GPa, nu = 0, alpha = 10e-6 1/K",
    "Clad Zircaloy: E = 100 GPa, nu = 0, alpha = 6e-6",
    "Gap gas 0.1 MPa fixed, no end load",
    "Contact: penalty; frictionModel tied, relax 1",
]

COMMON = [
    "Fuel UO2: E = 200 GPa, nu = 0, alpha = 10e-6 1/K",
    "Clad Zircaloy: E = 100 GPa, nu = 0, alpha = 6e-6",
    "p_cool = 15 MPa on the clad outside",
    "Gap gas 0.1 MPa fixed, no spring, no end load",
    "Fuel and clad at the same temperature:",
    "one step at 293 K, then 10 steps to 593 K",
    "Contact: penalty (gap 1 um closes under p_cool)",
    "frictionModel tied, relax 1",
]

CYCLE = [
    "Fuel and clad at the same temperature:",
    "two steps at 293 K, then 10 steps per phase",
    "293 -> 443 -> 293 -> 443 -> 593 -> 368 K",
    "Step 1: p_cool = 0, gap (1 um) open; then",
    "p_cool closes it, mu = 0.07",
]

CASES = {
    "1_fullStick": ("Tied friction: full stick and no friction",
                  ["N = 5, 10, 20 equal slices"] + COMMON + ["mu = 10 (stuck) and mu = 0 (no friction)",
                            "Reference: T = stick value, closed form"],
                  "stick", {}),
    "2_slipZone": ("Tied friction: slip zone at the top of the stack",
                 ["N = 5, 10, 20, 40 equal slices"] + COMMON + ["mu = 0.07: slip over about 40 mm at 593 K",
                           "Reference: exact Coulomb solution"],
                 "ramp", {}),
    "3_contactBottom": ("Tied friction: contact over the lower half only",
                      ["N = 4, 10, 20 equal slices"] + MATERIALS + [
                          "p_cool = 15 MPa, gap 5 um (open at 293 K)",
                          "Clad and lower half of the fuel: 293 -> 593 K",
                          "Upper half of the fuel: 293 -> 443 K",
                          "(one flat step, then 10 steps)",
                          "mu = 0.15",
                          "Reference: exact Coulomb solution"],
                      "contactBottom", {"openTop": True}),
    "5_loadUnload": ("Tied friction: heating and cooling (Masing)",
                   ["N = 5, 10, 20, 40 equal slices"] + MATERIALS + CYCLE + [
                       "Spring preload 1 kN (applied with the gap open)",
                       "p_cool: holds p = 14.5 MPa, or 15 MPa constant",
                       "Reference: exact Coulomb solution"],
                   "masing", {"spring": "1 kN"}),
    "4_openBottom": ("Tied friction: gap open over the lower half",
                   ["N = 4, 10, 20, 40 equal slices"] + MATERIALS + [
                       "Gap 5 um; steps 1-2 without p_cool (gap open),",
                       "step 2: upper fuel and clad to 443 K,",
                       "step 3: p_cool = 15 MPa closes the upper half",
                       "Then 10 steps: lower clad 443 -> 593 K",
                       "Spring preload 2 kN, mu = 0.3",
                       "Reference: exact Coulomb solution"],
                   "openBottom", {"openBottom": True, "spring": "2 kN"}),
    "6_mismatchStep": ("Tied friction: mismatch in the lower half only",
                     ["N = 4, 10, 20, 40 equal slices"] + MATERIALS + [
                         "p_cool = 15 MPa, gap 1 um (closed everywhere)",
                         "Lower half, fuel and clad: 293 -> 443 K",
                         "Upper half stays at 293 K",
                         "(one flat step, then 10 steps), mu = 0.07",
                         "Reference: exact Coulomb solution"],
                     "mismatchStep", {}),
    "7_noTension": ("Tied friction: no tension in the pellet stack",
                  ["N = 5, 10, 20, 40 equal slices"] + MATERIALS + CYCLE + [
                      "No spring; p_cool holds p = 14.5 MPa",
                      "fuelColumnTension false (default) and true",
                      "Reference: exact Coulomb solution"],
                  "noTension", {}),
}

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    for name, (title, data, kind, opts) in CASES.items():
        layout(os.path.join(here, name, "layout.svg"), title, data, kind, **opts)
        print("wrote", name + "/layout.svg")

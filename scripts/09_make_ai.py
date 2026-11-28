"""
09_make_ai.py — the whole font as one Adobe Illustrator file, plus per-glyph SVGs.

TsehaySlab_AllGlyphs.ai
  A PDF-based Illustrator document (the same container Illustrator itself
  writes; it opens directly with File > Open). One artboard, all vector:
    row 1   Thin · Regular · Black — all 495 Ethiopic glyphs, 24 per row
    row 2   Construction (Regular outline + pen skeleton, on-curve points,
            handles) · Fidel chart (34 families × 8 orders) · key metrics
  Every glyph is ONE compound path (overlaps merged), sitting on a drawn
  baseline and body line, labelled with its glyph name and code point.
  Scale: 1 font unit = SCALE pt (scale by 1/SCALE × 100 % for 1 unit = 1 pt).

svg/<Weight>/uniXXXX.svg
  One SVG per glyph per master, in font units (1 unit = 1 px), baseline at y = 1000.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT
import ufoLib2, pathops
from fontTools.pens.recordingPen import RecordingPen
from reportlab.pdfgen import canvas
from reportlab.lib.colors import Color

MASTERS = ["Thin", "Regular", "Black"]
ufos = {n: ufoLib2.Font.open(f"{ROOT}/build/TsehaySlab-{n}.ufo") for n in MASTERS}
CL = json.load(open(f"{ROOT}/build/centerlines.json"))
BP = json.load(open(f"{ROOT}/analysis/build_params.json"))
H_BODY, H_ASC = BP['H_body'], BP['H_asc']

SCALE = 0.16
CELL_W, CELL_H = 1400, 1500          # font units
BASE_IN_CELL = 420                    # baseline height inside a cell (units from cell bottom)
COLS = 20
BLACK = Color(0, 0, 0); GUIDE = Color(0.78, 0.78, 0.78); LABEL = Color(0.38, 0.38, 0.38)
LIGHT = Color(0.86, 0.86, 0.86); MID = Color(0.55, 0.55, 0.55)

names = sorted([g.name for g in ufos['Regular'] if g.unicodes and (
    0x1200 <= g.unicodes[0] <= 0x139F or 0x2D80 <= g.unicodes[0] <= 0x2DDF or 0xAB00 <= g.unicodes[0] <= 0xAB2F)],
    key=lambda n: ufos['Regular'][n].unicodes[0])
# layout: glyphs run left to right; a glyph wider than one cell (in any master) spans two
POS = {}
_c = _r = 0
for _nm in names:
    _adv = max(ufos[m][_nm].width for m in ("Thin", "Regular", "Black"))
    _span = 1 if _adv + 160 <= CELL_W else 2
    if _c + _span > COLS:
        _c = 0; _r += 1
    POS[_nm] = (_c, _r); _c += _span
    if _c >= COLS:
        _c = 0; _r += 1
ROWS = _r + (1 if _c else 0)


def merged(gl, gs):
    """overlap-free outline as a list of contours of segments"""
    path = pathops.Path()
    gl.draw(path.getPen(glyphSet=gs))
    path.simplify(fix_winding=True, keep_starting_points=False)
    rec = RecordingPen(); path.draw(rec)
    cons, cur, last, start = [], [], None, None
    for op, a in rec.value:
        if op == 'moveTo':
            cur = [('M', a[0])]; last = start = a[0]
        elif op == 'lineTo':
            cur.append(('L', a[0])); last = a[0]
        elif op == 'curveTo':
            cur.append(('C', a[0], a[1], a[2])); last = a[2]
        elif op == 'qCurveTo':
            offs, on = a[:-1], a[-1]
            for i, q1 in enumerate(offs):
                q2 = on if i == len(offs) - 1 else tuple((np.array(q1) + np.array(offs[i + 1])) / 2)
                q0 = np.array(last); q1a = np.array(q1); q2a = np.array(q2)
                cur.append(('C', tuple(q0 + 2 / 3 * (q1a - q0)), tuple(q2a + 2 / 3 * (q1a - q2a)), q2)); last = q2
        elif op in ('closePath', 'endPath'):
            if cur: cons.append(cur)
            cur = []
    return cons


OUT = {n: {} for n in MASTERS}
for n in MASTERS:
    for nm in names:
        OUT[n][nm] = merged(ufos[n][nm], ufos[n])


def draw_glyph(c, cons, x, y, s, fill=BLACK):
    """one fill operation with all sub-paths -> Illustrator compound path"""
    if not cons:
        return
    p = c.beginPath()
    X = lambda q: x + q[0] * s; Y = lambda q: y + q[1] * s
    for con in cons:
        for seg in con:
            if seg[0] == 'M': p.moveTo(X(seg[1]), Y(seg[1]))
            elif seg[0] == 'L': p.lineTo(X(seg[1]), Y(seg[1]))
            else: p.curveTo(X(seg[1]), Y(seg[1]), X(seg[2]), Y(seg[2]), X(seg[3]), Y(seg[3]))
        p.close()
    c.setFillColor(fill)
    c.drawPath(p, stroke=0, fill=1, fillMode=1)   # even-odd: overlaps are already merged


def guides(c, x0, y_base, width, s):
    c.setStrokeColor(GUIDE); c.setLineWidth(0.4)
    for h in (0, H_BODY):
        c.line(x0, y_base + h * s, x0 + width, y_base + h * s)


def block(c, title, ox, oy, s, painter):
    """grid of all glyphs; ox, oy = top-left of block"""
    c.setFillColor(BLACK); c.setFont("Helvetica-Bold", 30)
    c.drawString(ox, oy - 34, title)
    top = oy - 70
    cw, ch = CELL_W * s, CELL_H * s
    for r in range(ROWS):
        yb = top - (r + 1) * ch + BASE_IN_CELL * s
        guides(c, ox, yb, COLS * cw, s)
    for i, nm in enumerate(names):
        col, row = POS[nm]
        x = ox + col * cw + 80 * s
        yb = top - (row + 1) * ch + BASE_IN_CELL * s
        painter(c, nm, x, yb, s)
        cp = ufos['Regular'][nm].unicodes[0]
        c.setFillColor(LABEL); c.setFont("Helvetica", 6.5)
        c.drawString(x, yb - 300 * s, f"{nm}  U+{cp:04X}")
    return COLS * cw, 70 + ROWS * ch


def weight_painter(w):
    def paint(c, nm, x, yb, s):
        draw_glyph(c, OUT[w][nm], x, yb, s)
    return paint


def construction_painter(c, nm, x, yb, s):
    draw_glyph(c, OUT['Regular'][nm], x, yb, s, fill=LIGHT)
    cl = CL.get(nm, {}).get('Regular')
    if not cl:
        return
    dx = cl['dx']
    X = lambda q: x + (q[0] + dx) * s; Y = lambda q: yb + q[1] * s
    for st in cl['strokes']:
        p = c.beginPath()
        P0 = st['segs'][0]
        p.moveTo(X(P0[0]), Y(P0[0]))
        for P in st['segs']:
            p.curveTo(X(P[1]), Y(P[1]), X(P[2]), Y(P[2]), X(P[3]), Y(P[3]))
        if st['closed']:
            p.close()
        c.setStrokeColor(BLACK); c.setLineWidth(0.8)
        c.drawPath(p, stroke=1, fill=0)
        c.setLineWidth(0.3); c.setStrokeColor(MID)
        for P in st['segs']:
            c.line(X(P[0]), Y(P[0]), X(P[1]), Y(P[1])); c.line(X(P[3]), Y(P[3]), X(P[2]), Y(P[2]))
        c.setFillColor(BLACK)
        for P in st['segs']:
            c.rect(X(P[0]) - 0.9, Y(P[0]) - 0.9, 1.8, 1.8, stroke=0, fill=1)
        last = st['segs'][-1][3]; c.rect(X(last) - 0.9, Y(last) - 0.9, 1.8, 1.8, stroke=0, fill=1)


BASES = "ሀለሐመሠረሰሸቀበቨተቸኀነኘአከኸወዐዘዠየደጀገጠጨጰጸፀፈፐ"


def fidel(c, ox, oy, s):
    c.setFillColor(BLACK); c.setFont("Helvetica-Bold", 30)
    c.drawString(ox, oy - 34, "Fidel · 34 families × 8 orders · Regular")
    top = oy - 70; cw, ch = 1000 * s, 1150 * s
    byu = {ufos['Regular'][n].unicodes[0]: n for n in names}
    for bi, b in enumerate(BASES):
        half, r = divmod(bi, 17)
        for k in range(8):
            cp = ord(b) + k
            nm = byu.get(cp)
            if not nm:
                continue
            x = ox + half * (8 * cw + 120) + k * cw
            yb = top - (r + 1) * ch + 300 * s
            draw_glyph(c, OUT['Regular'][nm], x, yb, s)
    return 2 * 8 * cw + 120, 70 + 17 * ch


def main():
    s = SCALE
    bw = COLS * CELL_W * s
    gutter, margin = 160, 120
    row1_h = 70 + ROWS * CELL_H * s
    fid_s = 0.16
    fid_w, fid_h = 2 * 8 * 1000 * fid_s + 120, 70 + 17 * 1150 * fid_s
    W = margin * 2 + 3 * bw + 2 * gutter
    Hh = margin * 2 + 300 + row1_h + gutter + max(row1_h, fid_h)
    assert W <= 14400 and Hh <= 14400, (W, Hh)
    out = f"{ROOT}/out/illustrator/TsehaySlab_AllGlyphs.ai"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    c = canvas.Canvas(out, pagesize=(W, Hh), pageCompression=1)
    c.setTitle("Tsehay Slab — all glyphs"); c.setAuthor("The Tsehay Slab Project Authors")
    c.setSubject("Tsehay Slab, SIL Open Font License 1.1"); c.setCreator("Tsehay Slab build pipeline")
    top = Hh - margin
    # header
    c.setFillColor(BLACK); c.setFont("Helvetica-Bold", 120)
    c.drawString(margin, top - 120, "Tsehay Slab")
    c.setFont("Helvetica", 30); c.setFillColor(LABEL)
    c.drawString(margin, top - 180, f"All {len(names)} Ethiopic glyphs · Thin 100 · Regular 400 · Black 900 · "
                                    f"UPM 1000 · 1 font unit = {s} pt (scale {100 / s:.0f} % for 1 unit = 1 pt)")
    c.drawString(margin, top - 222, f"Grey lines: baseline 0 and Ethiopic body line {H_BODY:.0f}. Each glyph is one compound path. "
                                    "SIL Open Font License 1.1.")
    y = top - 300
    for i, w in enumerate(MASTERS):
        block(c, f"{w} · wght {[100, 400, 900][i]}", margin + i * (bw + gutter), y, s, weight_painter(w))
    y2 = y - row1_h - gutter
    block(c, "Construction · Regular outline + pen skeleton (squares on-curve, lines to handles)", margin, y2, s, construction_painter)
    fidel(c, margin + bw + gutter, y2, fid_s)
    # metrics key
    kx = margin + bw + gutter + fid_w + gutter; ky = y2
    c.setFillColor(BLACK); c.setFont("Helvetica-Bold", 30); c.drawString(kx, ky - 34, "Key numbers")
    M = BP['masters']; c.setFont("Helvetica", 22); c.setFillColor(LABEL)
    lines = [f"Body line {H_BODY:.0f} · Ethiopic ascender {H_ASC} · baseline 0",
             "Stem / hairline (u):",
             f"   Thin {M['Thin']['wv']:.1f} / {M['Thin']['wh']:.1f}",
             f"   Regular {M['Regular']['wv']:.1f} / {M['Regular']['wh']:.1f}",
             f"   Black {M['Black']['wv']:.1f} / {M['Black']['wh']:.1f}",
             "Slab thickness / foot overhang (u):",
             f"   Thin {M['Thin']['slab_t']:.1f} / {M['Thin']['foot_over']:.1f}",
             f"   Regular {M['Regular']['slab_t']:.1f} / {M['Regular']['foot_over']:.1f}",
             f"   Black {M['Black']['slab_t']:.1f} / {M['Black']['foot_over']:.1f}",
             "Pen contrast: w(θ) = wh + (wv − wh)·|sin θ|^1.2",
             "Full maths: spec/TsehaySlab_Spec.html"]
    for i, t in enumerate(lines):
        c.drawString(kx, ky - 90 - i * 36, t)
    c.showPage(); c.save()
    print(out, f"{W:.0f} x {Hh:.0f} pt", round(os.path.getsize(out) / 1e6, 2), "MB")

    # per-glyph SVGs
    for w in MASTERS:
        d = f"{ROOT}/out/svg/{w}"; os.makedirs(d, exist_ok=True)
        for nm in names:
            gl = ufos[w][nm]
            parts = []
            for con in OUT[w][nm]:
                for seg in con:
                    if seg[0] == 'M': parts.append(f"M{seg[1][0]:.1f} {1000 - seg[1][1]:.1f}")
                    elif seg[0] == 'L': parts.append(f"L{seg[1][0]:.1f} {1000 - seg[1][1]:.1f}")
                    else: parts.append("C" + " ".join(f"{q[0]:.1f} {1000 - q[1]:.1f}" for q in seg[1:]))
                parts.append("Z")
            adv = max(gl.width, 1)
            svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {adv} 1300" width="{adv}" height="1300">'
                   f'<title>Tsehay Slab {w} {nm} U+{gl.unicodes[0]:04X}</title>'
                   f'<path d="{"".join(parts)}" fill="#000" fill-rule="evenodd"/></svg>')
            open(f"{d}/{nm}.svg", "w").write(svg)
    print("svgs:", sum(len(os.listdir(f'{ROOT}/out/svg/{w}')) for w in MASTERS))


if __name__ == '__main__':
    main()

"""
01_analyze_sources.py — measure the two parent typefaces.

  Ethiopic parent : Menbere  (Aleme Tadesse / Sorkin Type, OFL)   wght 100–700
  Latin parent    : Bitter   (Sol Matas, OFL, slab serif)          wght 100–900

What we measure (all in font units, UPM 1000) and why:
  * vertical metrics (x-height, cap height, Ethiopic body height, overshoot)
      -> how Ethiopic lines up against Latin inside one font
  * stem (vertical stroke) and hairline (horizontal stroke) thickness per weight
      -> stroke-contrast model  w(θ) = w_h + (w_v - w_h)·|cos θ|^p
  * slab-serif geometry on Bitter (length beyond stem, slab thickness)
  * Bézier handle "tension" (handle length / distance to tangent intersection)
      -> the curve-tension character we later transplant onto the Ethiopic skeleton
  * curvature profile of a quarter bowl ('o' in Bitter, round strokes in Menbere)
Output: analysis/metrics.json + analysis/ANALYSIS.md
"""
import json, sys
import numpy as np
from fontTools.ttLib import TTFont
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import *

B = ROOT + "/build"
S = 2.0  # px per unit for measurement rasters


def gimg(font, ch, scale=S):
    cmap = font.getBestCmap(); g = cmap[ord(ch)]
    cs = glyph_contours(font, g)
    polys = flatten(cs, 24)
    allp = np.vstack(polys)
    x0, y1 = allp[:, 0].min() - 20, allp[:, 1].max() + 20
    W = int((allp[:, 0].max() + 20 - x0) * scale); H = int((y1 - allp[:, 1].min() + 20) * scale)
    img = rasterize(polys, scale, x0, y1, W, H)
    return img, x0, y1, cs


def runs(line):
    """lengths of consecutive True runs in a 1-D bool array"""
    d = np.diff(np.r_[0, line.astype(int), 0])
    s = np.where(d == 1)[0]; e = np.where(d == -1)[0]
    return e - s, s


def hrun_at(font, ch, y):
    img, x0, y1, _ = gimg(font, ch)
    r = int((y1 - y) * S)
    L, s = runs(img[r]); return L / S, x0 + s / S


def vrun_at(font, ch, x):
    img, x0, y1, _ = gimg(font, ch)
    c = int((x - x0) * S)
    L, s = runs(img[:, c]); return L / S, y1 - s / S


def bbox(font, ch):
    g = font.getBestCmap()[ord(ch)]
    gl = font['glyf'][g]; gl.recalcBounds(font['glyf'])
    return gl.xMin, gl.yMin, gl.xMax, gl.yMax


def smooth_runs(contour, max_turn=100):
    """TrueType splits one designed curve into several quadratics at implied
    on-curve points. To recover the designer's cubic we merge consecutive curve
    pieces that join with tangent continuity, cutting each run at horizontal /
    vertical extrema (where type designers put their on-curve points) or when
    accumulated turning exceeds `max_turn` degrees."""
    runs_, cur = [], []
    for seg in contour:
        if seg[0] != 'C':
            if cur: runs_.append(cur); cur = []
            continue
        if cur:
            a = cur[-1][3] - cur[-1][2]; b = seg[2] - seg[1]
            if np.linalg.norm(a) < 1e-6 or np.linalg.norm(b) < 1e-6 or \
               abs(a[0] * b[1] - a[1] * b[0]) / (np.linalg.norm(a) * np.linalg.norm(b)) > 0.03:
                runs_.append(cur); cur = []
            else:
                # extremum at the joint?  (tangent axis-aligned)
                ang = np.degrees(np.arctan2(b[1], b[0])) % 90
                if min(ang, 90 - ang) < 2.0:
                    runs_.append(cur); cur = []
        cur.append(seg[1:])
    if cur: runs_.append(cur)
    return runs_


def tension_stats(font, chars):
    T = []
    for ch in chars:
        g = font.getBestCmap().get(ord(ch))
        if not g:
            continue
        for c in glyph_contours(font, g):
            for run in smooth_runs(c):
                pts = np.vstack([[bez(P, t) for t in np.linspace(0, 1, 12)] for P in run])
                if np.linalg.norm(pts[-1] - pts[0]) < 40:
                    continue
                t0 = run[0][1] - run[0][0]; t1 = run[-1][2] - run[-1][3]
                if np.linalg.norm(t0) < 1e-6 or np.linalg.norm(t1) < 1e-6:
                    continue
                from common import _fit_one, _chord_params, _unit
                P = _fit_one(pts, _chord_params(pts), _unit(t0), _unit(t1))
                t = tension(P)
                if t:
                    T += [x for x in t if 0.2 < x < 1.2]
    T = np.array(T)
    return dict(n=int(len(T)), mean=float(T.mean()), median=float(np.median(T)),
                p25=float(np.percentile(T, 25)), p75=float(np.percentile(T, 75)))


def stroke_hist(font, chars):
    """Histogram ink runs over many scanlines: mode of horizontal runs = stem,
    mode of vertical runs = horizontal-stroke thickness."""
    hr, vr = [], []
    for ch in chars:
        img, *_ = gimg(font, ch, 1.0)
        for row in img[::3]:
            L, _ = runs(row); hr += list(L)
        for col in img.T[::3]:
            L, _ = runs(col); vr += list(L)
    def mode(a):
        a = np.array(a); a = a[(a > 3) & (a < 250)]
        h = np.bincount(a.astype(int)); k = 3
        sm = np.convolve(h, np.ones(k) / k, 'same')
        return float(np.argmax(sm))
    return mode(hr), mode(vr)


# Base (1st-order) Amharic consonants, used for statistics
BASE = "ሀለሐመሠረሰሸቀበቨተቸኀነኘአከኸወዐዘዠየደጀገጠጨጰጸፀፈፐ"

out = {"menbere": {}, "bitter": {}}
for w in (100, 250, 400, 700):
    f = TTFont(f"{B}/Menbere-{w}.ttf")
    d = {}
    os2 = f['OS/2']; d['xHeight'] = os2.sxHeight; d['capHeight'] = os2.sCapHeight
    tops = [bbox(f, c)[3] for c in BASE]; bots = [bbox(f, c)[1] for c in BASE]
    d['eth_top_median'] = float(np.median(tops)); d['eth_bottom_median'] = float(np.median(bots))
    d['eth_top_p90'] = float(np.percentile(tops, 90))
    d['latin_stem_l'] = float(hrun_at(f, 'l', 300)[0][0])
    Hb = bbox(f, 'H'); d['latin_bar_H'] = float(min(vrun_at(f, 'H', (Hb[0] + Hb[2]) / 2)[0]))
    st, hz = stroke_hist(f, BASE)
    d['eth_stem_mode'] = st; d['eth_hstroke_mode'] = hz
    adv = [f['hmtx'][f.getBestCmap()[ord(c)]][0] for c in BASE]
    d['eth_advance_median'] = float(np.median(adv))
    out['menbere'][w] = d

for w in (100, 400, 900):
    f = TTFont(f"{B}/Bitter-{w}.ttf")
    d = {}
    os2 = f['OS/2']; d['xHeight'] = os2.sxHeight; d['capHeight'] = os2.sCapHeight
    d['o_overshoot'] = float(-bbox(f, 'o')[1])
    L, X = hrun_at(f, 'l', 300); d['stem_l'] = float(L[0]); stemL = X[0]
    Hb = bbox(f, 'H'); d['bar_H'] = float(min(vrun_at(f, 'H', (Hb[0] + Hb[2]) / 2)[0]))
    nst, nhz = stroke_hist(f, "nmhuoedbpq")
    d['lc_stem_mode'] = nst; d['lc_hstroke_mode'] = nhz
    # slab serif of 'l' foot: total width at y=8 vs stem
    Lb, Xb = hrun_at(f, 'l', 6)
    foot_w = float(Lb.max()); foot_x = float(Xb[np.argmax(Lb)])
    d['foot_slab_width'] = foot_w
    d['foot_overhang_left'] = float(stemL - foot_x)
    d['foot_overhang_right'] = float(foot_x + foot_w - (stemL + L[0]))
    # slab thickness: vertical run in the overhang zone (left of the stem)
    vr, vy = vrun_at(f, 'l', stemL - d['foot_overhang_left'] * 0.5)
    d['slab_thickness'] = float(vr[-1])
    # bracket: how far above the slab the stem is still wider than the stem
    yb = None
    for y in np.arange(d['slab_thickness'], d['slab_thickness'] + 80, 1.0):
        Ly, _ = hrun_at(f, 'l', y)
        if Ly.max() <= L[0] + 1.0:
            yb = y; break
    d['bracket_height'] = float(yb - d['slab_thickness']) if yb else 0.0
    # top-left serif on 'n' (one-sided flag)
    nb = bbox(f, 'n')
    Ln, Xn = hrun_at(f, 'n', d['xHeight'] - 8)
    Ln2, Xn2 = hrun_at(f, 'n', 200)
    d['top_serif_overhang_left'] = float(Xn2[0] - Xn[0])
    d['n_advance'] = f['hmtx'][f.getBestCmap()[ord('n')]][0]
    d['n_lsb'] = float(nb[0]); d['n_rsb'] = float(d['n_advance'] - nb[2])
    out['bitter'][w] = d

# curve tension (shape character) at regular weight
fm = TTFont(f"{B}/Menbere-400.ttf"); fb = TTFont(f"{B}/Bitter-400.ttf")
out['tension'] = {
    'menbere_ethiopic': tension_stats(fm, BASE + "ሁሂሃሄህሆ"),
    'bitter_lowercase': tension_stats(fb, "abcdefghijklmnopqrstuvwxyz"),
    'bitter_o': tension_stats(fb, "oO"),
}
# curvature profile of Bitter 'o' outer contour (sampled κ·R, scale free)
cs = glyph_contours(fb, fb.getBestCmap()[ord('o')])
outer = max(cs, key=lambda c: np.ptp(np.vstack([s[1] for s in c])[:, 0]))
prof = []
for seg in outer:
    if seg[0] == 'C':
        for t in np.linspace(0, 1, 9):
            prof.append(abs(curvature(seg[1:], t)))
out['bitter_o_curvature_profile'] = [round(float(x) * 1000, 3) for x in prof]

# --- derived design decisions --------------------------------------------
m4, b4 = out['menbere'][400], out['bitter'][400]
scale = b4['capHeight'] / m4['capHeight']
out['derived'] = {
    'ethiopic_scale': scale,  # Menbere->Bitter vertical system
    'eth_body_height': m4['eth_top_median'] * scale,
    # Ethiopic stem relative to Latin stem inside Menbere (Ethiopic is drawn lighter)
    'eth_to_latin_stem_ratio': {w: out['menbere'][w]['eth_stem_mode'] / out['menbere'][w]['latin_stem_l']
                                for w in (100, 400, 700)},
    'bitter_contrast': {w: out['bitter'][w]['bar_H'] / out['bitter'][w]['stem_l'] for w in (100, 400, 900)},
}
fb9 = TTFont(f"{B}/Bitter-400.ttf")
out['bitter'][400]['ascender_h'] = float(bbox(fb9, 'h')[3])
out['bitter'][400]['descender_p'] = float(bbox(fb9, 'p')[1])
json.dump(out, open(ROOT + "/analysis/metrics.json", "w"), indent=2, default=float)
print(json.dumps(out['tension'], indent=1), json.dumps(out['derived'], indent=1))
print("asc/desc", out['bitter'][400]['ascender_h'], out['bitter'][400]['descender_p'])

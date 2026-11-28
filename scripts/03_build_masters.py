"""
03_build_masters.py — turn the Menbere pen skeletons into "Tsehay Slab" masters
using Bitter's slab-serif construction, and write UFO masters + designspace.

Construction model (all numbers come from analysis/metrics.json):

  Vertical system   Ethiopic body top = Bitter ascender (h) height, 772 u.
                    Skeleton y is remapped per weight so that, as strokes get
                    heavier, they grow *inward* (outer edges stay on baseline /
                    body line, + Bitter's measured overshoot for round strokes):
                      y' = Y0 + (y - c0)·(Y1 - Y0)/(c1 - c0)
                      Y0 = w_h/2 - ov,  Y1 = H - w_h/2 + ov
  Horizontal        counters are partially preserved by widening the skeleton
                    about its centre by 50 % of the added stem weight.
  Stroke contrast   width depends on the pen direction θ (Bitter's measured
                    hairline/stem ratio):  w(θ) = w_h + (w_v - w_h)·|sin θ|^1.2
  Offset curves     each skeleton cubic is offset on both sides; handle lengths
                    are rescaled by (1 - κ·d) (exact for circular arcs) and joints
                    use mitred normals  m = 2(n_a + n_b)/|n_a + n_b|².
  Curve tension     skeleton handles are blended 50 % toward Bitter's median
                    tension (0.61) — Latin curve character on Ethiopic paths.
  Serifs            feet on the baseline get Bitter's bracketed slab; stem tops
                    on the body line get Bitter's one-sided (left) top slab.
                    Serif length is clamped by the white space actually free next
                    to the stem, measured per glyph and per weight.
  Interpolation     every glyph has identical contour structure in all three
                    masters (Thin 100 / Regular 400 / Black 900); overlaps are
                    kept (variable-font practice) and removed for statics.
"""
import json, sys, math, copy, os
import numpy as np
from fontTools.ttLib import TTFont
from fontTools.designspaceLib import (DesignSpaceDocument, SourceDescriptor, InstanceDescriptor,
                                      AxisDescriptor, AxisLabelDescriptor)
import ufoLib2
from ufoLib2.objects import Glyph, Contour, Point
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import *

M = json.load(open(ROOT + "/analysis/metrics.json"))
SK = json.load(open(os.environ.get("TSEHAY_SK", ROOT + "/build/skeletons_fair.json")))
MB = TTFont(ROOT + "/build/Menbere-100.ttf")

FAMILY = "Tsehay Slab"
H = M['bitter']['400']['capHeight']                      # Ethiopic body line = Bitter cap height
SCALE = None   # set after measuring the skeleton body zone (Menbere body -> Bitter cap)
BITTER_TENSION = M['tension']['bitter_lowercase']['median']
TENSION_MIX = 0.5
ETH_STEM_RATIO = M['derived']['eth_to_latin_stem_ratio']


def bit(w, k):
    return M['bitter'][str(w)][k]


# ----- per-master parameters -------------------------------------------------
MASTERS = {}
for name, w, mb in (("Thin", 100, '100'), ("Regular", 400, '400'), ("Black", 900, '700')):
    stem = bit(w, 'lc_stem_mode') * ETH_STEM_RATIO[mb]
    if w == 900:
        stem *= 0.88            # Ethiopic density: Menbere itself stops at 700
    contrast = M['derived']['bitter_contrast'][str(w)]
    MASTERS[name] = dict(
        name=name, wght=w, wv=stem, wh=stem * contrast,
        ov=bit(w, 'o_overshoot'),
        slab_t=bit(w, 'slab_thickness') * 0.9,
        foot_over=bit(w, 'foot_overhang_left') * 0.75,
        top_over=bit(w, 'top_serif_overhang_left') * 0.75,
        brk_h=bit(w, 'bracket_height'),
        sb_k={100: 1.0, 400: 0.86, 900: 0.62}[w],
    )
WV_THIN = MASTERS['Thin']['wv']


def unit(v):
    n = np.linalg.norm(v); return v / n if n > 1e-9 else np.array([1.0, 0.0])


def rot90(v):
    return np.array([-v[1], v[0]])


def width_at(t, m, k=1.0):
    s = abs(t[1]) / max(np.linalg.norm(t), 1e-9)
    return k * (m['wh'] + (m['wv'] - m['wh']) * s ** 1.2)


# ----- skeleton preprocessing (shared by all masters) ------------------------

def seg_turn(P):
    a = P[1] - P[0] if np.linalg.norm(P[1] - P[0]) > 1e-6 else P[2] - P[0]
    b = P[3] - P[2] if np.linalg.norm(P[3] - P[2]) > 1e-6 else P[3] - P[1]
    ts = [unit(bez_d1(P, t)) for t in np.linspace(0, 1, 9)]
    tot = 0
    for u, v in zip(ts[:-1], ts[1:]):
        tot += math.degrees(math.acos(np.clip(u @ v, -1, 1)))
    return tot


def harmonize_tension(P):
    t = tension(P)
    if not t:
        return P
    p0, p1, p2, p3 = P
    t0 = (1 - TENSION_MIX) * t[0] + TENSION_MIX * BITTER_TENSION
    t1 = (1 - TENSION_MIX) * t[1] + TENSION_MIX * BITTER_TENSION
    if not (0.3 < t[0] < 1.0 and 0.3 < t[1] < 1.0):
        return P
    # X = tangent intersection; handle = X-direction scaled to new tension
    s, u = line_intersect(p0, p1 - p0, p3, p2 - p3)
    X = p0 + s * (p1 - p0)
    return (p0, p0 + (X - p0) * t0, p3 + (X - p3) * t1, p3)


def prep_stroke(st):
    segs = [tuple(np.array(x, float) for x in P) for P in st['segs']]
    corners = set(st['corners'])
    out, oc = [], set()
    for i, P in enumerate(segs):
        if i in corners:
            oc.add(len(out))
        P = harmonize_tension(P)
        pieces = [P]
        while True:
            nxt = []
            done = True
            for Q in pieces:
                if seg_turn(Q) > 100 and np.linalg.norm(Q[3] - Q[0]) > 12:
                    a, b = bez_split(Q, 0.5); nxt += [a, b]; done = False
                else:
                    nxt.append(Q)
            pieces = nxt
            if done or len(pieces) > 8:
                break
        out += pieces
    # drop degenerate segments
    keep = []
    for P in out:
        if np.linalg.norm(P[3] - P[0]) < 0.5 and keep:
            continue
        keep.append(P)
    patch = []
    rng = range(len(keep)) if st['closed'] else range(1, len(keep))
    for k in rng:
        a = tangents(keep[k - 1])[1]; b = tangents(keep[k])[0]
        if math.degrees(math.acos(np.clip(a @ b, -1, 1))) > 18:
            patch.append((k, 0.0))
    # tight curves: inner offset folds when radius < half stroke (Black ≈ 90 u)
    for i, P in enumerate(keep):
        ts = np.linspace(0.05, 0.95, 10)
        kap = [abs(curvature(P, t)) for t in ts]
        j = int(np.argmax(kap))
        if kap[j] > 1 / 95.0:
            patch.append((i, float(ts[j])))
    # never patch near a free end: the patch would poke through the terminal cut
    if not st['closed']:
        seglen = [sum(np.linalg.norm(bez(P, b) - bez(P, a)) for a, b in zip(np.linspace(0, 1, 9)[:-1], np.linspace(0, 1, 9)[1:])) for P in keep]
        cum = np.r_[0, np.cumsum(seglen)]; total = cum[-1]
        def arcpos(i, t): return cum[i] + t * seglen[i]
        patch = [(i, t) for i, t in patch
                 if not ((st.get('start') == 'free' and arcpos(i, t) < 100) or
                         (st.get('end') == 'free' and total - arcpos(i, t) < 100))]
        if st.get('start') == 'junction': patch.append((0, 0.0))
        if st.get('end') == 'junction': patch.append((len(keep) - 1, 1.0))
    return dict(closed=st['closed'], segs=keep, corners=sorted(oc), patch=patch,
                start=st.get('start'), end=st.get('end'))


def end_info(st):
    """classify free ends: foot / top / side / other (shared by masters)"""
    info = {}
    if st['closed']:
        return info
    for e in ('start', 'end'):
        if st[e] != 'free':
            continue
        if e == 'start':
            P = st['segs'][0]; pt = P[0]; out_dir = unit(P[0] - (P[1] if np.linalg.norm(P[1] - P[0]) > 1e-6 else P[2]))
        else:
            P = st['segs'][-1]; pt = P[3]; out_dir = unit(P[3] - (P[2] if np.linalg.norm(P[3] - P[2]) > 1e-6 else P[1]))
        ang = math.degrees(math.atan2(out_dir[1], out_dir[0]))
        from_vertical = math.degrees(math.atan2(abs(out_dir[0]), abs(out_dir[1])))
        info[e + '_cut'] = 'h' if from_vertical < 30 else ('v' if from_vertical > 60 else 'p')
        kind = 'other'
        if -120 <= ang <= -60 and pt[1] < 120:
            kind = 'foot'
        elif 60 <= ang <= 120 and pt[1] > 560:
            kind = 'top'
            if abs(pt[1] - BODY_END) < 45:
                info[e + '_snap'] = H
            elif ASC_END and abs(pt[1] - ASC_END) < 45:
                info[e + '_snap'] = H_ASC
        elif abs(ang) < 25 or abs(abs(ang) - 180) < 25:
            kind = 'side'
        info[e] = kind
    return info


# alignment zones of the skeleton (centre-line), measured on the base letters
def skeleton_zones():
    """centre-line alignment zones measured on the 34 base letters:
       C0  bottom of round strokes, C1  top of the Ethiopic body (ሀ ለ ሰ ...),
       ASC tops of ascending stems (ተ ቀ ከ ...), R thin half-stroke."""
    bots, tops, ups, rs = [], [], [], []
    for ch in "ሀለሐመሠረሰሸቀበቨተቸኀነኘአከኸወዐዘዠየደጀገጠጨጰጸፀፈፐ":
        g = SK.get(f"{ord(ch):04X}")
        if not g:
            continue
        ys = []
        for st in g['strokes']:
            rs.append(st['r'])
            segs = [[np.array(x) for x in P] for P in st['segs']]
            for P in segs:
                for t in np.linspace(0, 1, 15):
                    d = bez_d1(P, t)
                    if abs(d[1]) < 0.15 * np.linalg.norm(d):
                        ys.append(bez(P, t)[1])
            if not st['closed']:
                for e, P, pt, q in (('start', segs[0], segs[0][0], segs[0][1]), ('end', segs[-1], segs[-1][3], segs[-1][2])):
                    d = unit(pt - q)
                    if st[e] == 'free' and d[1] > 0.85:
                        ups.append(pt[1])
        lo = [y for y in ys if y < 60]; hi = [y for y in ys if 600 < y < 790]
        if lo: bots.append(min(lo))
        if hi: tops.append(max(hi))
    r = float(np.median(rs))
    body_ink = [u for u in ups if 650 < u < 790]
    asc = [u for u in ups if u > 800]
    return (float(np.median(bots)), float(np.median(tops)), r,
            float(np.median(body_ink)) if body_ink else float(np.median(tops)) + r,
            float(np.median(asc)) if asc else None)


C0, C1, R_THIN, BODY_END, ASC_END = skeleton_zones()
SCALE = H / (C1 + R_THIN)
H_ASC = round(H + (ASC_END - BODY_END) * SCALE) if ASC_END else None


# ----- master-space transform -------------------------------------------------

def make_xf(g, m, k):
    xs = [p[0] for st in g['strokes'] for P in st['segs'] for p in P] + [d['c'][0] for d in g['dots']]
    cx = (min(xs) + max(xs)) / 2 * SCALE if xs else 0
    wc = (max(xs) - min(xs)) * SCALE if xs else 0
    wh = m['wh'] * k
    ex = 1 + 0.5 * (m['wv'] * k - WV_THIN) / max(wc, 150)
    Y0 = wh / 2 - m['ov']; Y1 = H - wh / 2 + m['ov']
    c0, c1 = C0 * SCALE, C1 * SCALE
    def xf(p):
        x = p[0] * SCALE; y = p[1] * SCALE
        return np.array([cx + (x - cx) * ex, Y0 + (y - c0) * (Y1 - Y0) / (c1 - c0)])
    return xf


def xf_seg(P, xf):
    return tuple(xf(p) for p in P)


# ----- offsetting ----------------------------------------------------------------

def tangents(P):
    t0 = P[1] - P[0]
    if np.linalg.norm(t0) < 1e-6: t0 = P[2] - P[0]
    if np.linalg.norm(t0) < 1e-6: t0 = P[3] - P[0]
    t1 = P[3] - P[2]
    if np.linalg.norm(t1) < 1e-6: t1 = P[3] - P[1]
    if np.linalg.norm(t1) < 1e-6: t1 = P[3] - P[0]
    return unit(t0), unit(t1)


def offset_side(segs, widths, sign, closed, m, k):
    """segs: list of cubics; widths: per-joint widths (len n+1, or n if closed)
    returns list of cubic segments for the offset at sign*w/2"""
    n = len(segs)
    T = [tangents(P) for P in segs]
    J = []
    for kk in range(n + (0 if closed else 1)):
        if closed:
            a = T[kk - 1][1]; b = T[kk][0]; p = segs[kk][0]
        elif kk == 0:
            a = b = T[0][0]; p = segs[0][0]
        elif kk == n:
            a = b = T[-1][1]; p = segs[-1][3]
        else:
            a = T[kk - 1][1]; b = T[kk][0]; p = segs[kk][0]
        na, nb = rot90(a), rot90(b)
        s = na + nb; L2 = s @ s
        if L2 < 0.09:
            mit = na
        else:
            mit = 2 * s / L2                 # mitre vector, |mit| = 1/cos(φ/2)
            if np.linalg.norm(mit) > 2.0:    # mitre limit 2.0 (φ ≤ 120°)
                mit = unit(mit) * 2.0
        J.append(p + mit * sign * widths[kk] / 2)
    out = []
    for i, P in enumerate(segs):
        a = J[i]; b = J[(i + 1) % len(J)] if closed else J[i + 1]
        d0 = sign * widths[i] / 2; d1 = sign * widths[(i + 1) % len(widths)] / 2
        out.append(lsq_offset(P, a, b, d0, d1, sign, m, k))
    return out


def lsq_offset(P, A, B, d0, d1, sign, m, k):
    """Least-squares cubic for one side of the stroke.
    Endpoints A, B (joint points) and end tangents (= skeleton tangents) are fixed;
    the two handle lengths a0, a1 minimise  Σ |B(u_i) - O_i|²  over samples of the
    true offset  O(t) = C(t) + n(t)·sign·w(θ(t))/2 .  Normal equations (2×2) as in
    Schneider's fitter; 3 Newton re-parameterisation passes. Fallback / initial
    guess: the arc-exact scaling  a = |handle|·(1 - κ d)."""
    t0, t1 = tangents(P)
    ts = np.linspace(0.08, 0.92, 11)
    O = []
    for t in ts:
        c = bez(P, t); tg = unit(bez_d1(P, t))
        O.append(c + rot90(tg) * sign * width_at(tg, m, k) / 2)
    pts = np.vstack([A, np.array(O), B])
    seg = np.linalg.norm(B - A) + 1e-9
    # initial guess (arc formula)
    k0 = curvature(P, 0.0); k1 = curvature(P, 1.0)
    g0 = np.linalg.norm(P[1] - P[0]) * np.clip(1 - k0 * d0, 0.15, 2.5)
    g1 = np.linalg.norm(P[2] - P[3]) * np.clip(1 - k1 * d1, 0.15, 2.5)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]; u /= u[-1] if u[-1] > 0 else 1
    a0, a1 = g0, g1
    for it in range(4):
        b1 = 3 * (1 - u) ** 2 * u; b2 = 3 * (1 - u) * u ** 2
        A0 = np.outer(b1, t0); A1 = np.outer(b2, -t1)     # handle points: A + a0·t0,  B - a1·t1
        base = np.outer((1 - u) ** 3 + b1, A) + np.outer(b2 + u ** 3, B)
        r = pts - base
        C00 = (A0 * A0).sum(); C01 = (A0 * A1).sum(); C11 = (A1 * A1).sum()
        X0 = (A0 * r).sum(); X1 = (A1 * r).sum()
        det = C00 * C11 - C01 * C01
        if abs(det) > 1e-9:
            a0 = (X0 * C11 - X1 * C01) / det; a1 = (C00 * X1 - C01 * X0) / det
        else:
            a0, a1 = g0, g1
        a0 = float(np.clip(a0, 0.02 * seg, 1.6 * seg)); a1 = float(np.clip(a1, 0.02 * seg, 1.6 * seg))
        Q = (A, A + t0 * a0, B - t1 * a1, B)
        u = np.clip(np.array([uu - ((bez(Q, uu) - p) @ bez_d1(Q, uu)) /
                              max(bez_d1(Q, uu) @ bez_d1(Q, uu) + (bez(Q, uu) - p) @ bez_d2(Q, uu), 1e-9)
                              for uu, p in zip(u, pts)]), 0, 1)
        u[0], u[-1] = 0, 1
    return (A, A + t0 * a0, B - t1 * a1, B)


def stroke_contours(st, m, k, xf):
    segs = [xf_seg(P, xf) for P in st['segs']]
    # snaps for feet / tops (shared classification, per-master geometry)
    segs = [list(P) for P in segs]
    ends = st['_ends']
    for e, kind in ends.items():
        if kind not in ('foot', 'top'):
            continue
        if e == 'start':
            P = segs[0]; i_end, i_h = 0, 1
        else:
            P = segs[-1]; i_end, i_h = 3, 2
        target = 0.0 if kind == 'foot' else ends.get(e + '_snap')
        if target is None:
            continue
        dy = target - P[i_end][1]
        P[i_end] = P[i_end] + np.array([0, dy]); P[i_h] = P[i_h] + np.array([0, dy])
    segs = [tuple(P) for P in segs]
    patches = []
    for kj, tt in st['patch']:
        J = bez(segs[kj], tt)
        tg = bez_d1(segs[kj], min(max(tt, 0.02), 0.98))
        rr = 0.47 * min(width_at(tg, m, k), width_at(rot90(tg), m, k))
        patches.append([(J + rr * np.array([math.cos(t), math.sin(t)]), 'line')
                        for t in np.linspace(0, 2 * math.pi, 8, endpoint=False)])
    st['_patches_tmp'] = patches
    # junction extensions (line segments overlapping into the other stroke)
    if not st['closed']:
        if st['start'] == 'junction':
            t0, _ = tangents(segs[0]); w = width_at(t0, m, k)
            q = segs[0][0] - t0 * max(0.42 * w, 1.5)
            segs = [(q, q + (segs[0][0] - q) / 3, q + 2 * (segs[0][0] - q) / 3, segs[0][0])] + segs
        if st['end'] == 'junction':
            _, t1 = tangents(segs[-1]); w = width_at(t1, m, k)
            q = segs[-1][3] + t1 * max(0.42 * w, 1.5)
            a = segs[-1][3]
            segs = segs + [(a, a + (q - a) / 3, a + 2 * (q - a) / 3, q)]
    n = len(segs)
    T = [tangents(P) for P in segs]
    if st['closed']:
        widths = [width_at(T[i - 1][1] + T[i][0], m, k) for i in range(n)]
    else:
        widths = [width_at(T[0][0], m, k)] + \
                 [width_at(T[i - 1][1] + T[i][0], m, k) for i in range(1, n)] + [width_at(T[-1][1], m, k)]
    L = offset_side(segs, widths, +1, st['closed'], m, k)
    R = offset_side(segs, widths, -1, st['closed'], m, k)
    if st['closed']:
        return [L, R], segs, widths
    # terminal cuts: free ends are cut on the horizontal (stems), the vertical
    # (horizontal strokes) or perpendicular (true diagonals) — slab-style terminals
    L = [list(P) for P in L]; R = [list(P) for P in R]
    for e in ('start', 'end'):
        cut = ends.get(e + '_cut')
        if not cut or cut == 'p':
            continue
        if e == 'start':
            C = segs[0][0]; tg = tangents(segs[0])[0]; sides = [(L[0], 0, 1), (R[0], 0, 1)]
        else:
            C = segs[-1][3]; tg = tangents(segs[-1])[1]; sides = [(L[-1], 3, 2), (R[-1], 3, 2)]
        wcap = width_at(tg, m, k)
        for Pp, ie, ih in sides:
            S = Pp[ie]
            lam = (C[1] - S[1]) / tg[1] if cut == 'h' else (C[0] - S[0]) / tg[0]
            lam = float(np.clip(lam, -0.6 * wcap, 0.6 * wcap))
            dv = tg * lam
            Pp[ie] = S + dv; Pp[ih] = Pp[ih] + dv
    L = [tuple(P) for P in L]; R = [tuple(P) for P in R]
    # open: L forward, cap, R backward, cap
    Rrev = [(P[3], P[2], P[1], P[0]) for P in reversed(R)]
    contour = L + [('line', L[-1][3], Rrev[0][0])] + Rrev + [('line', Rrev[-1][3], L[0][0])]
    return [contour], segs, widths


def contour_to_points(c):
    """our segment list -> list of (x, y, type) for UFO: first point is on-curve"""
    pts = []
    for seg in c:
        if isinstance(seg[0], str):
            pts.append((seg[2], 'line'))
        else:
            P = seg
            pts += [(P[1], None), (P[2], None), (P[3], 'curve')]
    return pts


def poly_points(poly):
    return [(np.array(p, float), 'line') for p in poly]


def signed_area_pts(pts):
    xy = np.array([p for p, _ in pts])
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def reverse_pts(pts):
    """reverse a closed point list keeping UFO semantics (segment types move)"""
    # rebuild as segments: each on-curve point ends a segment; segment = offs + on
    segs, buf = [], []
    for p, t in pts:
        buf.append((p, t))
        if t is not None:
            segs.append(buf); buf = []
    # pts list starts after the last on-curve (closed): last segment's end = start point
    start = segs[-1][-1][0]
    ons = [s[-1][0] for s in segs]
    new = []
    prev_on = [start] + ons[:-1]
    for i in range(len(segs) - 1, -1, -1):
        s = segs[i]
        offs = [p for p, t in s[:-1]]
        typ = s[-1][1]
        new += [(o, None) for o in reversed(offs)] + [(prev_on[i], typ)]
    return new


# ----- serifs -------------------------------------------------------------------

def _edges(polys):
    E = []
    for P in polys:
        Q = np.roll(P, -1, axis=0); E.append(np.c_[P, Q])
    return np.vstack(E) if E else np.zeros((0, 4))


def free_space(ink_polys, x, y0, y1, direction, limit=260):
    """horizontal white distance from x (going `direction`) to other ink,
    checked on several scan lines between y0 and y1"""
    E = ink_polys if isinstance(ink_polys, np.ndarray) else _edges(ink_polys)
    if len(E) == 0:
        return limit
    ax, ay, bx, by = E.T
    best = limit
    for y in np.linspace(y0, y1, 6):
        m = (ay - y) * (by - y) < 0
        if not m.any():
            continue
        xi = ax[m] + (y - ay[m]) * (bx[m] - ax[m]) / (by[m] - ay[m])
        dx = (xi - x) * direction
        dx = dx[dx > 0.5]
        if len(dx):
            best = min(best, float(dx.min()))
    return best


def foot_serif(edgeL, edgeR, dirv, m, k, polys_other):
    t = m['slab_t'] * k ** 0.5; bh = m['brk_h']
    hw = (edgeR[0] - edgeL[0])
    fl = free_space(polys_other, edgeL[0] - 0.5, 1, t + bh, -1)
    fr = free_space(polys_other, edgeR[0] + 0.5, 1, t + bh, +1)
    oL = max(1.5, min(m['foot_over'], 0.42 * fl)); oR = max(1.5, min(m['foot_over'], 0.42 * fr))
    bwL = min(oL * 0.8, bh * 1.6); bwR = min(oR * 0.8, bh * 1.6)
    # stem edges at height y (stems may lean): edge(y) = edge0 + dirv * (y / dirv_y)
    def ex(e, y):
        return e[0] + (dirv[0] / dirv[1]) * y if abs(dirv[1]) > 1e-3 else e[0]
    xl0, xr0 = edgeL[0], edgeR[0]
    xlt, xrt = ex(edgeL, t + bh), ex(edgeR, t + bh)
    xls, xrs = ex(edgeL, t), ex(edgeR, t)
    A = np.array([xl0 - oL, 0.0]); B = np.array([xr0 + oR, 0.0]); C = np.array([xr0 + oR, t])
    D = np.array([xrs + bwR, t]); E = np.array([xrt, t + bh]); F = np.array([xlt, t + bh])
    G = np.array([xls - bwL, t]); Hh = np.array([xl0 - oL, t])
    pts = [(A, 'line'), (B, 'line'), (C, 'line'), (D, 'line'),
           (D + np.array([-bwR * 0.55, 0]), None), (E + np.array([0, -bh * 0.55]), None), (E, 'curve'),
           (F, 'line'),
           (F + np.array([0, -bh * 0.55]), None), (G + np.array([bwL * 0.55, 0]), None), (G, 'curve'),
           (Hh, 'line')]
    return pts


def top_serif(edgeL, edgeC, m, k, polys_other):
    H = edgeC[1]
    t = m['slab_t'] * k ** 0.5; bh = m['brk_h']
    fl = free_space(polys_other, edgeL[0] - 0.5, H - t - bh, H - 1, -1)
    o = max(1.5, min(m['top_over'], 0.45 * fl))
    bw = min(o * 0.8, bh * 1.6)
    xl = edgeL[0]; xc = edgeC[0]
    A = np.array([xl - o, H]); B = np.array([xc, H]); C = np.array([xc, H - t - bh])
    D = np.array([xl, H - t - bh]); E = np.array([xl - bw, H - t]); F = np.array([xl - o, H - t])
    return [(A, 'line'), (B, 'line'), (C, 'line'), (D, 'line'),
            (D + np.array([0, bh * 0.55]), None), (E + np.array([bw * 0.55, 0]), None), (E, 'curve'),
            (F, 'line')]


# ----- glyph builder -------------------------------------------------------------

def flatten_pts(pts, steps=8):
    out = []; prev = pts[-1][0]; buf = []
    for p, t in pts:
        if t is None:
            buf.append(p); continue
        if t == 'curve' and len(buf) == 2:
            P = (prev, buf[0], buf[1], p)
            out += [bez(P, s) for s in np.linspace(0, 1, steps, endpoint=False)[1:]]
        out.append(p); prev = p; buf = []
    return np.array(out)


def build_glyph(g, m, k=1.0):
    xf = make_xf(g, m, k)
    contours = []          # list of point lists
    g.setdefault('_center', {})[m['name']] = []
    roles = []             # 'fill' (clockwise) or 'hole' (counter-clockwise)
    strokes_geo = []
    for st in g['_strokes']:
        cs, segs, widths = stroke_contours(st, m, k, xf)
        pts_list = []
        for c in cs:
            if st['closed']:
                pts = [(P[1], None) for P in []]
                pts = []
                for P in c:
                    pts += [(P[1], None), (P[2], None), (P[3], 'curve')]
            else:
                pts = contour_to_points(c)
            pts_list.append(pts)
        strokes_geo.append((st, segs, widths, pts_list))
        g['_center'][m['name']].append({'closed': st['closed'],
                                        'segs': [[[float(v) for v in p] for p in P] for P in segs]})
        contours += pts_list
        if st['closed']:
            a0, a1 = abs(signed_area_pts(pts_list[0])), abs(signed_area_pts(pts_list[1]))
            roles += ['fill', 'hole'] if a0 >= a1 else ['hole', 'fill']
        else:
            roles += ['fill'] * len(pts_list)
        for pc in st['_patches_tmp']:
            contours.append(pc); roles.append('fill')
    # serifs
    stroke_polys = [flatten_pts(p) for p in contours]
    for si, (st, segs, widths, pts_list) in enumerate(strokes_geo):
        if st['closed']:
            continue
        others = _edges([flatten_pts(p) for sj, sg in enumerate(strokes_geo) if sj != si for p in sg[3]])
        for e, kind in st['_ends'].items():
            if kind not in ('foot', 'top') or e.endswith('_snap') or e.endswith('_cut'):
                continue
            if e == 'start':
                P = segs[0]; pt = P[0]; d_in = unit(P[1] - P[0] if np.linalg.norm(P[1] - P[0]) > 1e-6 else P[2] - P[0]); w = widths[0]
            else:
                P = segs[-1]; pt = P[3]; d_in = unit(P[2] - P[3] if np.linalg.norm(P[2] - P[3]) > 1e-6 else P[1] - P[3]); w = widths[-1]
            # stem edges at the end (perpendicular to the stem direction)
            nrm = unit(rot90(d_in))
            ea = pt + nrm * w / 2; eb = pt - nrm * w / 2
            eL, eR = (ea, eb) if ea[0] < eb[0] else (eb, ea)
            # snap the cut to be horizontal at the end
            eL = np.array([eL[0], pt[1]]); eR = np.array([eR[0], pt[1]])
            if kind == 'foot':
                contours.append(foot_serif(eL, eR, d_in if d_in[1] > 0 else -d_in, m, k, others))
            else:
                contours.append(top_serif(eL, pt, m, k, others))
            roles.append('fill')
            st['_serifs'] = st.get('_serifs', 0) + 1
    # healing patches (positions recorded relative to the skeleton, shared by masters)
    for hv in g.get('_heal', []):
        si, sj, tt, nu, mu, sz = hv[m['name']]
        segs_c = [tuple(np.array(p) for p in P) for P in g['_center'][m['name']][si]['segs']]
        P = segs_c[sj]
        C = bez(P, tt); tg = unit(bez_d1(P, min(max(tt, 0.01), 0.99))); nrm = rot90(tg)
        w = width_at(tg, m, k)
        q = C + nrm * nu * w / 2 + tg * mu * w / 2
        hs = max(sz * w, 1.0)
        contours.append([(q + hs * (tg + nrm), 'line'), (q + hs * (tg - nrm), 'line'),
                         (q + hs * (-tg - nrm), 'line'), (q + hs * (-tg + nrm), 'line')])
        roles.append('fill')
    # dots: squares
    for d in g['dots']:
        c = xf(np.array(d['c']))
        side = m['dot']
        hs = side / 2
        contours.append([(c + np.array([-hs, -hs]), 'line'), (c + np.array([-hs, hs]), 'line'),
                         (c + np.array([hs, hs]), 'line'), (c + np.array([hs, -hs]), 'line')])
        roles.append('fill')
    return contours, roles


def oriented_polys(contours, roles):
    polys = []
    for c, r in zip(contours, roles):
        P = flatten_pts(c, 10)
        a = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
        if (a > 0) == (r == 'fill'):
            P = P[::-1]
        polys.append(P)
    return polys


def exact_holes(polys):
    """exact non-zero union with skia-pathops; returns the hole contours of the
    result as (centroid, extent, area)."""
    import pathops
    from fontTools.pens.recordingPen import RecordingPen
    path = pathops.Path()
    pen = path.getPen()
    for P in polys:
        pen.moveTo(tuple(P[0]))
        for q in P[1:]:
            pen.lineTo(tuple(q))
        pen.closePath()
    path.simplify(fix_winding=True)
    rec = RecordingPen(); path.draw(rec)
    cons, cur = [], []
    for op, args in rec.value:
        if op == 'moveTo': cur = [args[0]]
        elif op in ('lineTo',): cur.append(args[0])
        elif op in ('curveTo', 'qCurveTo'): cur += list(args)
        elif op in ('closePath', 'endPath'):
            if len(cur) > 2: cons.append(np.array(cur, float))
            cur = []
    if not cons:
        return []
    areas = [0.5 * float(np.sum(c[:, 0] * np.roll(c[:, 1], -1) - np.roll(c[:, 0], -1) * c[:, 1])) for c in cons]
    big = max(range(len(cons)), key=lambda i: abs(areas[i]))
    outer_sign = np.sign(areas[big])
    out = []
    for c, a in zip(cons, areas):
        if np.sign(a) != outer_sign:
            out.append((c.mean(axis=0), float(max(np.ptp(c[:, 0]), np.ptp(c[:, 1]))), abs(a)))
    return out


def find_specks(contours, roles, max_area=60):
    polys = oriented_polys(contours, roles)
    return [(q, ext) for q, ext, a in exact_holes(polys) if a <= max_area]


def locate_on_skeleton(g, mname, m, k, q):
    best = None
    for si, st in enumerate(g['_center'][mname]):
        for sj, P in enumerate(st['segs']):
            P = [np.array(p) for p in P]
            for tt in np.linspace(0, 1, 41):
                d = np.linalg.norm(bez(P, tt) - q)
                if best is None or d < best[0]:
                    best = (d, si, sj, tt, P)
    d, si, sj, tt, P = best
    tg = unit(bez_d1(P, min(max(tt, 0.01), 0.99))); nrm = rot90(tg)
    w = width_at(tg, m, k)
    nu = float(np.clip(((q - bez(P, tt)) @ nrm) / (w / 2), -4.0, 4.0))
    mu = float(np.clip(((q - bez(P, tt)) @ tg) / (w / 2), -4.0, 4.0))
    return si, sj, float(tt), nu, mu


def holes(contours, roles, step=4.0):
    """count enclosed white regions (counters) via raster flood fill"""
    from scipy import ndimage
    polys = []
    for c, r in zip(contours, roles):
        P = flatten_pts(c, 6)
        a = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
        if (a > 0) == (r == 'fill'):
            P = P[::-1]
        polys.append(P)
    allp = np.vstack(polys)
    x0, y1 = allp[:, 0].min() - 10, allp[:, 1].max() + 10
    W = int((allp[:, 0].max() + 10 - x0) / step) + 1; Hh = int((y1 - allp[:, 1].min() + 10) / step) + 1
    img = rasterize(polys, 1 / step, x0, y1, W, Hh)
    lab, n = ndimage.label(~img)
    border = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    sizes = [int((lab == i).sum()) for i in range(1, n + 1) if i not in border]
    sizes = [x for x in sizes if x >= 8]   # ignore raster specks
    return sorted(sizes, reverse=True)


# ----- Latin from Bitter ---------------------------------------------------------
LATIN_RANGES = [(0x20, 0x7E), (0xA0, 0xFF), (0x2010, 0x2027), (0x2030, 0x203A), (0x20AC, 0x20AC),
                (0x2122, 0x2122), (0x2212, 0x2212), (0x25CC, 0x25CC)]


def latin_glyphs():
    fonts = {n: TTFont(f"{ROOT}/build/Bitter-{m['wght']}.ttf") for n, m in MASTERS.items()}
    cmap = fonts['Regular'].getBestCmap()
    res = {}
    for cp in sorted(cmap):
        if not any(a <= cp <= b for a, b in LATIN_RANGES):
            continue
        gname = cmap[cp]
        per = {}
        ok = True
        for n, f in fonts.items():
            cs = glyph_contours(f, f.getBestCmap()[cp])
            per[n] = (cs, f['hmtx'][f.getBestCmap()[cp]][0])
        sig = lambda cs: [tuple(s[0] for s in c) for c in cs]
        if not (sig(per['Thin'][0]) == sig(per['Regular'][0]) == sig(per['Black'][0])):
            ok = False
        if ok:
            res[cp] = per
        else:
            print("latin incompatible, skipped:", hex(cp), gname)
    return res


def seglist_to_pts(c):
    pts = []
    for s in c:
        if s[0] == 'L':
            pts.append((s[2], 'line'))
        else:
            pts += [(s[2], None), (s[3], None), (s[4], 'curve')]
    return pts


# ----- main ----------------------------------------------------------------------

def main():
    # dot size from Bitter's period
    for n, m in MASTERS.items():
        f = TTFont(f"{ROOT}/build/Bitter-{m['wght']}.ttf")
        gl = f['glyf'][f.getBestCmap()[ord('.')]]; gl.recalcBounds(f['glyf'])
        m['dot'] = float(gl.xMax - gl.xMin) * 0.98
    print("zones C0 C1 R BODY ASC:", C0, C1, R_THIN, BODY_END, ASC_END, "SCALE", SCALE, "H", H, "H_ASC", H_ASC)
    for n, m in MASTERS.items():
        print(n, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in m.items()})

    # shared skeleton prep
    for key, g in SK.items():
        g['_strokes'] = []
        for st in g['strokes']:
            ps = prep_stroke(st)
            if not ps['segs']:
                continue
            ps['_ends'] = end_info(ps)
            g['_strokes'].append(ps)

    ufos = {}
    for n, m in MASTERS.items():
        u = ufoLib2.Font()
        u.info.familyName = FAMILY; u.info.styleName = n
        u.info.unitsPerEm = 1000
        u.info.xHeight = round(bit(m['wght'], 'xHeight')); u.info.capHeight = round(bit(m['wght'], 'capHeight'))
        u.info.ascender = 935; u.info.descender = -265
        u.info.versionMajor = 1; u.info.versionMinor = 0
        u.info.copyright = ("Copyright 2026 The Tsehay Slab Project Authors. Derived from Menbere "
                            "(Copyright 2022 The Menbere Project Authors, https://github.com/SorkinType/Menbere) "
                            "and Bitter (Copyright 2011 The Bitter Project Authors, https://github.com/solmatas/BitterPro).")
        u.info.openTypeNameLicense = "This Font Software is licensed under the SIL Open Font License, Version 1.1."
        u.info.openTypeNameLicenseURL = "https://openfontlicense.org"
        u.info.openTypeNameDesigner = "The Tsehay Slab Project Authors"
        u.info.openTypeOS2WeightClass = m['wght']
        u.info.postscriptUnderlinePosition = -120; u.info.postscriptUnderlineThickness = 50   # one value for the whole family
        ufos[n] = u

    report = {}
    clamp_log = {}
    global CENTER, HEAL_LOG
    CENTER = {}; HEAL_LOG = {}
    for key, g in sorted(SK.items()):
        cp = g['cp']
        # weight clamp from centre-line gaps (keeps counters open in Black)
        ks = {}
        for n, m in MASTERS.items():
            k = 1.0
            if g.get('min_gap'):
                gap = g['min_gap'] * SCALE
                k = min(1.0, gap / (1.35 * m['wv']))
            ks[n] = max(k, 0.7)
        # counter check in Black: keep every Regular counter alive
        reg_cs, reg_roles = build_glyph(g, MASTERS['Regular'], ks['Regular'])
        reg_holes = holes(reg_cs, reg_roles)
        for _ in range(8):
            blk_cs, blk_roles = build_glyph(g, MASTERS['Black'], ks['Black'])
            bh = holes(blk_cs, blk_roles)
            ok = len(bh) >= len(reg_holes) and all(b >= 0.22 * r for b, r in zip(bh, reg_holes))
            if ok or ks['Black'] <= 0.7:
                break
            ks['Black'] -= 0.05
        if ks['Black'] < 0.999 or ks['Regular'] < 0.999:
            clamp_log[g['char']] = {k: round(v, 2) for k, v in ks.items()}
        # healing: patch every pinhole, at the same skeleton-relative spot in all masters.
        # Holes are found exactly (pathops) using the *final* winding (decided on Regular).
        g['_heal'] = []
        for it in range(8):
            built = {n: build_glyph(g, m, ks[n]) for n, m in MASTERS.items()}
            rc, rroles = built['Regular']
            flips_ = [(signed_area_pts(c) > 0) == (r == 'fill') for c, r in zip(rc, rroles)]
            found = False
            for n, m in MASTERS.items():
                cs, _ = built[n]
                polys = []
                for c, f in zip(cs, flips_):
                    P_ = flatten_pts(c, 10)
                    polys.append(P_[::-1] if f else P_)
                for q, ext, area in exact_holes(polys):
                    if area > 60 or area < 0.5:
                        continue
                    si, sj, tt, nu, mu = locate_on_skeleton(g, n, m, ks[n], q)
                    P_ = [np.array(p) for p in g['_center'][n][si]['segs'][sj]]
                    w_ = width_at(bez_d1(P_, min(max(tt, 0.01), 0.99)), m, ks[n])
                    sz = (ext / 2 + 5) / w_
                    hv = {mm: (si, sj, tt, 0.0, 0.0, 0.05) for mm in MASTERS}
                    hv[n] = (si, sj, tt, nu, mu, float(sz))
                    g['_heal'].append(hv)
                    found = True
            if not found:
                break
        HEAL_LOG[g['char']] = len(g['_heal'])
        # spacing from Menbere thin sidebearings
        lsb0 = (g['xMin']) * SCALE; rsb0 = (g['adv'] - g['xMax']) * SCALE
        for n, m in MASTERS.items():
            cs, roles = build_glyph(g, m, ks[n])
            report.setdefault(n, {})[key] = cs
            if n == 'Regular':
                final_roles = roles
        # orientation decided once on Regular, applied everywhere (compatibility)
        flips = [(signed_area_pts(c) > 0) == (r == 'fill') for c, r in zip(report['Regular'][key], final_roles)]
        for n, m in MASTERS.items():
            cs = report[n][key]
            assert len(cs) == len(flips)
            cs = [reverse_pts(c) if f else c for c, f in zip(cs, flips)]
            allp = np.vstack([np.array([p for p, _ in c]) for c in cs]) if cs else np.zeros((1, 2))
            xmin, xmax = allp[:, 0].min(), allp[:, 0].max()
            if 0x135D <= cp <= 0x135F:          # combining marks: zero width, centred left of origin
                dx = -300 - (xmin + xmax) / 2; adv = 0
            else:
                lsb = max(8.0, lsb0 * m['sb_k']); rsb = max(8.0, rsb0 * m['sb_k'])
                dx = lsb - xmin; adv = (xmax - xmin) + lsb + rsb
            CENTER.setdefault(g['name'], {'cp': cp})[n] = {
                'dx': float(dx), 'adv': float(adv), 'strokes': g['_center'][n],
                'dots': [[float(v) for v in make_xf(g, m, ks[n])(np.array(d['c']))] for d in g['dots']]}
            gl = ufos[n].newGlyph(g['name'])
            gl.unicodes = [cp]; gl.width = round(adv)
            for c in cs:
                con = Contour()
                # UFO: rotate so that the list starts with an on-curve point is not required
                for p, t in c:
                    con.points.append(Point(float(p[0] + dx), float(p[1]), type=t))
                gl.contours.append(con)

    # Latin
    lat = latin_glyphs()
    names = set(ufos['Regular'].keys())
    for cp, per in lat.items():
        name = f"uni{cp:04X}" if cp > 0x7E or cp < 0x21 else None
        if cp == 0x20: name = "space"
        if name is None:
            from fontTools.agl import UV2AGL
            name = UV2AGL.get(cp, f"uni{cp:04X}")
        if name in names:
            continue
        for n in MASTERS:
            cs, adv = per[n]
            gl = ufos[n].newGlyph(name); gl.unicodes = [cp]; gl.width = adv
            for c in cs:
                con = Contour()
                for p, t in seglist_to_pts(c):
                    con.points.append(Point(float(p[0]), float(p[1]), type=t))
                gl.contours.append(con)
    # .notdef
    for n, m in MASTERS.items():
        gl = ufos[n].newGlyph(".notdef"); gl.width = 500
        w = round(m['wv'] * 0.6)
        for rect, rev in (((50, 0, 450, 700), False), ((50 + w, w, 450 - w, 700 - w), True)):
            x0, y0, x1, y1 = rect
            pts = [(x0, y0), (x0, y1), (x1, y1), (x1, y0)]
            if rev: pts = pts[::-1]
            con = Contour([Point(x, y, type='line') for x, y in pts]); gl.contours.append(con)
        order = [".notdef", "space"] + sorted(k for k in ufos[n].keys() if k not in (".notdef", "space"))
        ufos[n].glyphOrder = order

    # vertical metrics from real extents
    ymax = max(max((p.y for c in gl.contours for p in c.points), default=0) for u in ufos.values() for gl in u)
    ymin = min(min((p.y for c in gl.contours for p in c.points), default=0) for u in ufos.values() for gl in u)
    for n, u in ufos.items():
        u.info.openTypeHheaAscender = int(ymax + 30); u.info.openTypeHheaDescender = int(ymin - 30)
        u.info.openTypeHheaLineGap = 0
        u.info.openTypeOS2TypoAscender = int(ymax + 30); u.info.openTypeOS2TypoDescender = int(ymin - 30)
        u.info.openTypeOS2TypoLineGap = 0
        u.info.openTypeOS2WinAscent = int(ymax + 30); u.info.openTypeOS2WinDescent = int(-(ymin - 30))
        u.info.openTypeOS2Selection = [7]  # USE_TYPO_METRICS
        u.info.openTypeOS2VendorID = "NONE"
        u.info.openTypeOS2Type = []          # fsType 0: installable embedding (OFL)
        u.save(f"{ROOT}/build/TsehaySlab-{n}.ufo", overwrite=True)
    print("vertical extents", ymin, ymax)

    # compatibility check
    bad = []
    for name in ufos['Regular'].keys():
        sigs = []
        for n in MASTERS:
            gl = ufos[n][name]
            sigs.append([tuple(p.type for p in c.points) for c in gl.contours])
        if not (sigs[0] == sigs[1] == sigs[2]):
            bad.append(name)
    print("incompatible glyphs:", bad[:20], len(bad))

    # designspace
    ds = DesignSpaceDocument()
    ax = AxisDescriptor(); ax.tag = 'wght'; ax.name = 'Weight'; ax.minimum = 100; ax.default = 400; ax.maximum = 900
    labels = [(100, 'Thin'), (200, 'ExtraLight'), (300, 'Light'), (400, 'Regular'), (500, 'Medium'),
              (600, 'SemiBold'), (700, 'Bold'), (800, 'ExtraBold'), (900, 'Black')]
    ax.axisLabels = [AxisLabelDescriptor(name=l, userValue=v, elidable=(v == 400)) for v, l in labels]
    ds.addAxis(ax)
    for n, m in MASTERS.items():
        s = SourceDescriptor(); s.filename = f"TsehaySlab-{n}.ufo"; s.path = f"{ROOT}/build/TsehaySlab-{n}.ufo"; s.familyName = FAMILY; s.styleName = n
        s.location = {'Weight': m['wght']}
        ds.addSource(s)
    for v, l in labels:
        i = InstanceDescriptor(); i.familyName = FAMILY; i.styleName = l; i.location = {'Weight': v}
        i.filename = f"instances/TsehaySlab-{l}.ufo"; i.path = f"{ROOT}/build/instances/TsehaySlab-{l}.ufo"
        i.postScriptFontName = f"TsehaySlab-{l}"
        # style linking: Regular/Bold form the RIBBI pair; other weights get their own legacy family
        if l in ("Regular", "Bold"):
            i.styleMapFamilyName = FAMILY; i.styleMapStyleName = l.lower()
        else:
            i.styleMapFamilyName = f"{FAMILY} {l}"; i.styleMapStyleName = "regular"
        ds.addInstance(i)
    ds.write(f"{ROOT}/build/TsehaySlab.designspace")
    json.dump({'clamped': clamp_log, 'C0': C0, 'C1': C1, 'body_end': BODY_END, 'asc_end': ASC_END, 'H_body': H, 'H_asc': H_ASC, 'scale': SCALE,
               'masters': MASTERS}, open(ROOT + "/analysis/build_params.json", "w"), indent=1, default=float)
    print("clamped glyphs:", len(clamp_log))
    print("healed glyphs:", sum(1 for v in HEAL_LOG.values() if v), "patches:", sum(HEAL_LOG.values()))
    json.dump(CENTER, open(ROOT + "/build/centerlines.json", "w"))


if __name__ == '__main__':
    main()

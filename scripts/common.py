"""
common.py — shared geometry helpers for the Tsehay Slab build.

Everything here is plain numpy + fontTools so the pipeline is reproducible:
  * outline extraction from TrueType (quadratic) glyphs, promoted to cubics
  * a non-zero-winding scanline rasterizer (so we never depend on a GUI renderer)
  * cubic Bézier evaluation, derivatives, curvature, and "tension" measurement
  * Philip J. Schneider's least-squares cubic fitting (Graphics Gems, 1990)
"""
import math
import numpy as np
from fontTools.pens.recordingPen import RecordingPen, DecomposingRecordingPen
from fontTools.pens.basePen import BasePen

import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.environ.get("TSEHAY_SRC", ROOT + "/src_fonts")

# --------------------------------------------------------------------------
# Outline extraction
# --------------------------------------------------------------------------

def glyph_contours(font, gname):
    """Return list of contours; each contour = list of segments
    ('L', p0, p1) or ('C', p0, p1, p2, p3). Quadratics are degree-elevated
    exactly to cubics (C1 = Q0 + 2/3(Q1-Q0), C2 = Q2 + 2/3(Q1-Q2))."""
    gs = font.getGlyphSet()
    pen = DecomposingRecordingPen(gs)
    gs[gname].draw(pen)
    contours, cur, start, last = [], [], None, None
    for op, args in pen.value:
        if op == "moveTo":
            start = last = np.array(args[0], float); cur = []
        elif op == "lineTo":
            p = np.array(args[0], float); cur.append(("L", last, p)); last = p
        elif op == "curveTo":
            pts = [np.array(a, float) for a in args]
            # curveTo may carry several off-curves (implied on-curves) — split
            if len(pts) == 3:
                cur.append(("C", last, pts[0], pts[1], pts[2])); last = pts[2]
            else:
                raise ValueError("unexpected multi-off cubic")
        elif op == "qCurveTo":
            pts = [np.array(a, float) if a is not None else None for a in args]
            offs, on = pts[:-1], pts[-1]
            if on is None:  # closed all-off-curve contour
                on = (offs[0] + offs[-1]) / 2
                last = on
            for i, q1 in enumerate(offs):
                q2 = on if i == len(offs) - 1 else (q1 + offs[i + 1]) / 2
                q0 = last
                c1 = q0 + 2 / 3 * (q1 - q0); c2 = q2 + 2 / 3 * (q1 - q2)
                cur.append(("C", q0, c1, c2, q2)); last = q2
        elif op in ("closePath", "endPath"):
            if cur and np.linalg.norm(last - start) > 1e-6:
                cur.append(("L", last, start))
            if cur: contours.append(cur)
            cur = []
    return contours


def flatten(contours, steps=16):
    polys = []
    for c in contours:
        pts = []
        for seg in c:
            if seg[0] == "L":
                pts.append(seg[1])
            else:
                for t in np.linspace(0, 1, steps, endpoint=False):
                    pts.append(bez(seg[1:], t))
        polys.append(np.array(pts))
    return polys

# --------------------------------------------------------------------------
# Rasterizer (non-zero winding, supersampled per scanline)
# --------------------------------------------------------------------------

def rasterize(polys, scale, x0, y0, W, H):
    """Rasterize polygons (font units) into a bool image HxW.
    pixel (col,row) center maps to font (x0 + (col+.5)/scale, y0 - (row+.5)/scale)."""
    img = np.zeros((H, W), bool)
    edges = []
    for P in polys:
        Q = np.roll(P, -1, axis=0)
        for a, b in zip(P, Q):
            if a[1] == b[1]:
                continue
            edges.append((a[0], a[1], b[0], b[1]))
    if not edges:
        return img
    E = np.array(edges)
    ys = y0 - (np.arange(H) + 0.5) / scale
    xs_cent = x0 + (np.arange(W) + 0.5) / scale
    ax, ay, bx, by = E.T
    ymin = np.minimum(ay, by); ymax = np.maximum(ay, by)
    wdir = np.where(by > ay, 1, -1)
    for r, y in enumerate(ys):
        m = (ymin <= y) & (ymax > y)
        if not m.any():
            continue
        t = (y - ay[m]) / (by[m] - ay[m])
        xc = ax[m] + t * (bx[m] - ax[m])
        order = np.argsort(xc)
        xc = xc[order]; wd = wdir[m][order]
        wind = np.cumsum(wd)
        # spans where winding != 0
        for i in range(len(xc) - 1):
            if wind[i] != 0:
                c0 = int(np.ceil((xc[i] - x0) * scale - 0.5))
                c1 = int(np.floor((xc[i + 1] - x0) * scale - 0.5))
                if c1 >= c0:
                    img[r, max(c0, 0):min(c1 + 1, W)] = True
    return img

# --------------------------------------------------------------------------
# Bézier math
# --------------------------------------------------------------------------

def bez(P, t):
    p0, p1, p2, p3 = P
    mt = 1 - t
    return mt**3 * p0 + 3 * mt * mt * t * p1 + 3 * mt * t * t * p2 + t**3 * p3


def bez_d1(P, t):
    p0, p1, p2, p3 = P
    mt = 1 - t
    return 3 * mt * mt * (p1 - p0) + 6 * mt * t * (p2 - p1) + 3 * t * t * (p3 - p2)


def bez_d2(P, t):
    p0, p1, p2, p3 = P
    return 6 * (1 - t) * (p2 - 2 * p1 + p0) + 6 * t * (p3 - 2 * p2 + p1)


def curvature(P, t):
    d1 = bez_d1(P, t); d2 = bez_d2(P, t)
    den = (d1 @ d1) ** 1.5
    return 0.0 if den < 1e-12 else (d1[0] * d2[1] - d1[1] * d2[0]) / den


def bez_split(P, t):
    p0, p1, p2, p3 = P
    a = p0 + (p1 - p0) * t; b = p1 + (p2 - p1) * t; c = p2 + (p3 - p2) * t
    d = a + (b - a) * t; e = b + (c - b) * t; f = d + (e - d) * t
    return (p0, a, d, f), (f, e, c, p3)


def line_intersect(p, d, q, e):
    """intersection of p + s d and q + u e; returns (s, u) or None"""
    den = d[0] * e[1] - d[1] * e[0]
    if abs(den) < 1e-9:
        return None
    w = q - p
    s = (w[0] * e[1] - w[1] * e[0]) / den
    u = (w[0] * d[1] - w[1] * d[0]) / den
    return s, u


def tension(P):
    """Handle tension in the sense used by type designers (FontLab 'tension'):
    each handle's length divided by the distance from its on-curve point to the
    intersection of the two tangents. Returns (t0, t1) or None if the tangents
    don't meet in front of the segment (inflected / straight-ish)."""
    p0, p1, p2, p3 = P
    d0 = p1 - p0; d1 = p2 - p3
    if np.linalg.norm(d0) < 1e-6 or np.linalg.norm(d1) < 1e-6:
        return None
    r = line_intersect(p0, d0, p3, d1)
    if r is None:
        return None
    s, u = r
    if s <= 0 or u <= 0:
        return None
    return 1.0 / s, 1.0 / u   # |handle| / |p0 -> X| = 1/s because X = p0 + s*d0

# --------------------------------------------------------------------------
# Schneider curve fitting
# --------------------------------------------------------------------------

def _chord_params(pts):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return d / d[-1] if d[-1] > 0 else d


def _fit_one(pts, u, t0, t1):
    p0, p3 = pts[0], pts[-1]
    A0 = np.outer(3 * (1 - u) ** 2 * u, t0)
    A1 = np.outer(3 * (1 - u) * u ** 2, t1)
    C = np.zeros((2, 2)); X = np.zeros(2)
    tmp = pts - (np.outer((1 - u) ** 3 + 3 * (1 - u) ** 2 * u, p0) + np.outer(3 * (1 - u) * u ** 2 + u ** 3, p3))
    C[0, 0] = (A0 * A0).sum(); C[0, 1] = C[1, 0] = (A0 * A1).sum(); C[1, 1] = (A1 * A1).sum()
    X[0] = (A0 * tmp).sum(); X[1] = (A1 * tmp).sum()
    det = C[0, 0] * C[1, 1] - C[0, 1] ** 2
    seg = np.linalg.norm(p3 - p0)
    if abs(det) > 1e-12:
        a0 = (X[0] * C[1, 1] - X[1] * C[0, 1]) / det
        a1 = (C[0, 0] * X[1] - C[1, 0] * X[0]) / det
    else:
        a0 = a1 = seg / 3
    eps = 1e-6 * seg
    if a0 < eps or a1 < eps or a0 > 2 * seg or a1 > 2 * seg:
        a0 = a1 = seg / 3
    return (p0, p0 + t0 * a0, p3 + t1 * a1, p3)


def _max_err(P, pts, u):
    q = np.array([bez(P, t) for t in u])
    d = np.linalg.norm(q - pts, axis=1)
    i = int(np.argmax(d))
    return d[i], i


def _reparam(P, pts, u):
    out = []
    for p, t in zip(pts, u):
        q = bez(P, t) - p; d1 = bez_d1(P, t); d2 = bez_d2(P, t)
        num = q @ d1; den = d1 @ d1 + q @ d2
        out.append(t - num / den if abs(den) > 1e-12 else t)
    out = np.clip(np.array(out), 0, 1)
    return out


def _unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else v


def fit_cubics(pts, err, t0=None, t1=None, depth=0):
    """Fit a sequence of cubic Béziers to an open polyline, max error `err`."""
    pts = np.asarray(pts, float)
    if len(pts) < 2:
        return []
    if t0 is None:
        t0 = _unit(pts[min(3, len(pts) - 1)] - pts[0])
    if t1 is None:
        t1 = _unit(pts[max(-4, -len(pts))] - pts[-1])
    if len(pts) == 2:
        dist = np.linalg.norm(pts[1] - pts[0]) / 3
        return [(pts[0], pts[0] + t0 * dist, pts[1] + t1 * dist, pts[1])]
    u = _chord_params(pts)
    P = _fit_one(pts, u, t0, t1)
    e, split = _max_err(P, pts, u)
    if e < err:
        return [P]
    if e < err * 4:
        for _ in range(8):
            u = _reparam(P, pts, u)
            P = _fit_one(pts, u, t0, t1)
            e, split = _max_err(P, pts, u)
            if e < err:
                return [P]
    if depth > 12 or len(pts) < 5:
        return [P]
    split = min(max(split, 2), len(pts) - 3)
    tc = _unit(pts[split - 1] - pts[split + 1])
    left = fit_cubics(pts[:split + 1], err, t0, tc, depth + 1)
    right = fit_cubics(pts[split:], err, -tc, t1, depth + 1)
    return left + right

"""
02b_fair_skeletons.py — curve fairing of the pen skeletons.

The raw skeleton fit (02) follows the raster faithfully, wobbles included. Fairing
turns it into a type-designer's path:

  1. dense resample of every stroke (1.5 u), split at hard corners (> 55°)
  2. arc-length Gaussian smoothing, σ = 5 u, ends pinned (removes raster wobble
     below ~15 u wavelength while keeping the letter's drawing)
  3. on-curve points at every horizontal / vertical extremum, with the tangent
     there made exactly horizontal / vertical (clean outlines, hinting-friendly)
  4. each extremum-to-extremum span fitted by Schneider least squares, tol 2.5 u
  5. spans that deviate < 2 u from their chord become straight lines; straight
     lines within 3° of vertical / horizontal are made exactly vertical /
     horizontal (adjacent handles move with them, so G1 continuity is kept)
  6. free ends whose tangent is within 10° of vertical get an exactly vertical
     end tangent (clean feet / stem tops for the slabs)
Output: build/skeletons_fair.json (same schema as skeletons.json)
"""
import json, sys, math
import numpy as np
from scipy import ndimage
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import *

SK = json.load(open(ROOT + "/build/skeletons.json"))
STEP = 1.5
SIGMA_U = 5.0


def unit(v):
    n = np.linalg.norm(v); return v / n if n > 1e-9 else v


def sample_stroke(segs, corners):
    """returns dense polyline + indices where corners are"""
    pts, cidx = [], []
    for i, P in enumerate(segs):
        P = [np.array(p) for p in P]
        L = sum(np.linalg.norm(bez(P, a) - bez(P, b)) for a, b in zip(np.linspace(0, 1, 20)[:-1], np.linspace(0, 1, 20)[1:]))
        n = max(2, int(L / STEP))
        ts = np.linspace(0, 1, n + 1)
        if i in corners and pts:
            cidx.append(len(pts) - 1)
        for t in (ts if not pts else ts[1:]):
            pts.append(bez(P, t))
    return np.array(pts), cidx


def smooth_piece(p, closed=False):
    sig = SIGMA_U / STEP
    if len(p) < 7:
        return p
    if closed:
        q = ndimage.gaussian_filter1d(p, sig, axis=0, mode='wrap')
        return q
    # pad by point reflection so the ends keep their direction
    k = int(3 * sig) + 1
    k = min(k, len(p) - 1)
    head = 2 * p[0] - p[1:k + 1][::-1]
    tail = 2 * p[-1] - p[-k - 1:-1][::-1]
    q = ndimage.gaussian_filter1d(np.vstack([head, p, tail]), sig, axis=0, mode='nearest')[k:-k]
    q[0], q[-1] = p[0], p[-1]
    return q


def extrema(p, margin=10.0, merge=10.0):
    d = np.diff(p, axis=0)
    out = []
    for ax in (0, 1):
        s = np.sign(d[:, ax])
        for i in range(1, len(s)):
            if s[i] != 0 and s[i - 1] != 0 and s[i] != s[i - 1]:
                out.append((i, 1 - ax))   # tangent axis: y-extremum -> horizontal tangent (axis 0)
    # filter near ends & merge close ones
    arc = np.r_[0, np.cumsum(np.linalg.norm(d, axis=1))]
    res = []
    for i, ax in sorted(out):
        if arc[i] < margin or arc[-1] - arc[i] < margin:
            continue
        if res and arc[i] - arc[res[-1][0]] < merge:
            continue
        res.append((i, ax))
    return res


def axis_tangent(p, i, ax):
    """unit tangent at sample i, snapped to axis ax (0 = horizontal, 1 = vertical)"""
    t = p[min(i + 2, len(p) - 1)] - p[max(i - 2, 0)]
    if ax == 0:
        return np.array([math.copysign(1, t[0]), 0.0])
    return np.array([0.0, math.copysign(1, t[1])])


def end_tangent(p, at_start, snap):
    q = p if at_start else p[::-1]
    n = min(len(q) - 1, 6)
    t = unit(q[n] - q[0])          # pointing into the stroke
    if snap:
        ang = math.degrees(math.atan2(abs(t[0]), abs(t[1])))
        if ang < 10:
            t = np.array([0.0, math.copysign(1, t[1])])
    return t


def fit_span(p, t0, t1):
    segs = fit_cubics(p, 2.5, t0, t1)
    out = []
    for P in segs:
        P = [np.array(x) for x in P]
        chord = P[3] - P[0]; L = np.linalg.norm(chord)
        if L > 1e-6:
            # straightness: max distance of the curve from its chord
            dev = max(abs(chord[0] * (bez(P, t) - P[0])[1] - chord[1] * (bez(P, t) - P[0])[0]) / L for t in np.linspace(0, 1, 9))
            if dev < 2.0 and len(segs) == 1 or dev < 1.0:
                P = [P[0], P[0] + chord / 3, P[0] + 2 * chord / 3, P[3]]
        out.append(P)
    return out


def snap_lines(segs):
    """exactly vertical / horizontal straight lines (keeps neighbours attached)"""
    for i, P in enumerate(segs):
        chord = P[3] - P[0]; L = np.linalg.norm(chord)
        if L < 30:
            continue
        straight = np.allclose(P[1], P[0] + chord / 3, atol=0.05) and np.allclose(P[2], P[0] + 2 * chord / 3, atol=0.05)
        if not straight:
            continue
        ang = math.degrees(math.atan2(abs(chord[1]), abs(chord[0])))
        if ang > 87:      # vertical
            x = (P[0][0] + P[3][0]) / 2
            moves = [(0, np.array([x - P[0][0], 0.0])), (3, np.array([x - P[3][0], 0.0]))]
        elif ang < 3:     # horizontal
            y = (P[0][1] + P[3][1]) / 2
            moves = [(0, np.array([0.0, y - P[0][1]])), (3, np.array([0.0, y - P[3][1]]))]
        else:
            continue
        for idx, dv in moves:
            P[idx] = P[idx] + dv
            if idx == 0 and i > 0:
                segs[i - 1][3] = segs[i - 1][3] + dv; segs[i - 1][2] = segs[i - 1][2] + dv
            if idx == 3 and i < len(segs) - 1:
                segs[i + 1][0] = segs[i + 1][0] + dv; segs[i + 1][1] = segs[i + 1][1] + dv
        c = P[3] - P[0]
        P[1] = P[0] + c / 3; P[2] = P[0] + 2 * c / 3
    return segs


def fair_stroke(st):
    segs = st['segs']; closed = st['closed']
    p, cidx = sample_stroke(segs, set(st['corners']))
    if len(p) < 3:
        return st
    bounds = [0] + cidx + [len(p) - 1]
    out, corner_joints = [], []
    for a, b in zip(bounds[:-1], bounds[1:]):
        piece = smooth_piece(p[a:b + 1], closed=closed and len(bounds) == 2)
        if closed and len(bounds) == 2:
            piece[-1] = piece[0]
        ex = extrema(piece)
        cuts = [0] + [i for i, _ in ex] + [len(piece) - 1]
        axes = {i: ax for i, ax in ex}
        first_piece = (a == 0); last_piece = (b == len(p) - 1)
        for j, (u, v) in enumerate(zip(cuts[:-1], cuts[1:])):
            span = piece[u:v + 1]
            if len(span) < 2:
                continue
            # tangent at span start (pointing forward) and at span end (pointing backward)
            if u in axes:
                t0 = axis_tangent(piece, u, axes[u])
            else:
                t0 = end_tangent(span, True, snap=(first_piece and u == 0 and not closed and st.get('start') == 'free'))
            if v in axes:
                t1 = -axis_tangent(piece, v, axes[v])
            else:
                t1 = end_tangent(span, False, snap=(last_piece and v == len(piece) - 1 and not closed and st.get('end') == 'free'))
            if out and j == 0:
                corner_joints.append(len(out))
            out += fit_span(span, t0, t1)
    out = snap_lines([list(P) for P in out])
    return {**st, 'segs': [[list(map(float, x)) for x in P] for P in out], 'corners': corner_joints}


if __name__ == '__main__':
    res = {}
    before = after = 0
    for k, g in SK.items():
        ng = dict(g); ng['strokes'] = []
        for st in g['strokes']:
            before += len(st['segs'])
            fs = fair_stroke(st)
            after += len(fs['segs'])
            ng['strokes'].append(fs)
        res[k] = ng
    json.dump(res, open(ROOT + "/build/skeletons_fair.json", "w"))
    print(f"segments: {before} -> {after}")

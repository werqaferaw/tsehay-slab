"""
07_spec_data.py — gather every number the specification shows.

For each Ethiopic glyph:
  outlines (overlaps merged) for Thin / Regular / Black as SVG path data,
  the Regular pen skeleton, and for every skeleton segment:
     control points P0..P3, handle tension (t0, t1), turning angle,
     minimum radius of curvature, arc length, pen width at its start.
Global: zone values, master parameters, tension distributions, fairness
(curvature inflections per 1000 u of pen path) before vs after fairing, QA.
Output: build/spec_data.json
"""
import json, sys, math, os, importlib.util
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import ufoLib2, pathops
from fontTools.pens.recordingPen import RecordingPen
from fontTools.pens.svgPathPen import SVGPathPen

sys.argv = [sys.argv[0]]
spec = importlib.util.spec_from_file_location('bm', ROOT + "/scripts/03_build_masters.py")
bm = importlib.util.module_from_spec(spec); spec.loader.exec_module(bm)

MASTERS = ["Thin", "Regular", "Black"]
ufos = {n: ufoLib2.Font.open(f"{ROOT}/build/TsehaySlab-{n}.ufo") for n in MASTERS}
CL = json.load(open(f"{ROOT}/build/centerlines.json"))
BP = json.load(open(f"{ROOT}/analysis/build_params.json"))
MET = json.load(open(f"{ROOT}/analysis/metrics.json"))
RAW = json.load(open(f"{ROOT}/build/skeletons.json"))
FAIR = json.load(open(f"{ROOT}/build/skeletons_fair.json"))


def svg_union(gl, gs):
    path = pathops.Path()
    gl.draw(path.getPen(glyphSet=gs))
    path.simplify(fix_winding=True, keep_starting_points=False)
    pen = SVGPathPen(None, ntos=lambda v: str(int(round(v))))
    path.draw(pen)
    return pen.getCommands()


def seg_stats(P, m):
    P = [np.array(p, float) for p in P]
    ts = np.linspace(0, 1, 33)
    pts = np.array([bez(P, t) for t in ts])
    L = float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())
    ks = [abs(curvature(P, t)) for t in ts]
    kmax = max(ks)
    rmin = (1 / kmax) if kmax > 1e-6 else None
    tg = [unit_(bez_d1(P, t)) for t in ts]
    turn = sum(math.degrees(math.acos(float(np.clip(a @ b, -1, 1)))) for a, b in zip(tg[:-1], tg[1:]))
    tt = tension(P)
    chord = P[3] - P[0]; cl = np.linalg.norm(chord)
    straight = bool(cl > 1e-6 and np.allclose(P[1], P[0] + chord / 3, atol=0.2) and np.allclose(P[2], P[0] + 2 * chord / 3, atol=0.2))
    w0 = bm.width_at(tg[0], bm.MASTERS[m], 1.0)
    return dict(L=round(L, 1), rmin=None if rmin is None or rmin > 5000 else round(rmin, 1), turn=round(turn, 1),
                t=None if (not tt or straight or not (0.05 < tt[0] < 1.6 and 0.05 < tt[1] < 1.6)) else [round(tt[0], 3), round(tt[1], 3)], s=straight, w=round(w0, 1))


def unit_(v):
    n = np.linalg.norm(v); return v / n if n > 1e-9 else v


def inflections(strokes):
    """fairness metric: curvature sign changes per 1000 u of pen path"""
    n, L = 0, 0.0
    for st in strokes:
        ks, ls = [], []
        for P in st['segs']:
            P = [np.array(p) for p in P]
            for t in np.linspace(0, 1, 12, endpoint=False):
                ks.append(curvature(P, t))
            pts = np.array([bez(P, t) for t in np.linspace(0, 1, 12)])
            L += float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())
        ks = np.array(ks)
        sig = ks[np.abs(ks) > 1 / 3000.0]        # ignore near-straight noise
        n += int(np.sum(np.sign(sig[1:]) != np.sign(sig[:-1])))
    return n, L


glyphs = []
all_t = []
seg_total = 0
fair_raw, fair_new = [0, 0.0], [0, 0.0]
for name in sorted([g.name for g in ufos['Regular'] if g.unicodes and (0x1200 <= g.unicodes[0] <= 0x139F or 0x2D80 <= g.unicodes[0] <= 0x2DDF or 0xAB00 <= g.unicodes[0] <= 0xAB2F)],
                   key=lambda n: ufos['Regular'][n].unicodes[0]):
    cp = ufos['Regular'][name].unicodes[0]
    key = f"{cp:04X}"
    item = {'n': name, 'u': key, 'c': chr(cp), 'adv': [], 'd': [], 'pts': [], 'con': 0}
    for m in MASTERS:
        gl = ufos[m][name]
        item['adv'].append(gl.width)
        item['d'].append(svg_union(gl, ufos[m]))
        item['pts'].append(sum(len(c.points) for c in gl.contours))
    item['con'] = len(ufos['Regular'][name].contours)
    cl = CL.get(name, {}).get('Regular')
    strokes = []
    if cl and key in FAIR:
        dx = cl['dx']
        fair_strokes = [bm.prep_stroke(s) for s in FAIR[key]['strokes']]
        for si, st in enumerate(cl['strokes']):
            segs = [[[round(p[0] + dx, 1), round(p[1], 1)] for p in P] for P in st['segs']]
            stats = [seg_stats(P, 'Regular') for P in segs]
            for s_ in stats:
                if s_['t'] and s_['turn'] >= 15:      # true curves only: near-straight spans have no meaningful tension
                    all_t += s_['t']
            seg_total += len(segs)
            ends = {}
            if si < len(fair_strokes) and not fair_strokes[si]['closed']:
                fs = fair_strokes[si]
                ei = bm.end_info(fs)
                ends = {'s': fs.get('start'), 'e': fs.get('end'),
                        'sk': ei.get('start'), 'ek': ei.get('end'), 'sc': ei.get('start_cut'), 'ec': ei.get('end_cut')}
            strokes.append({'cl': 1 if st['closed'] else 0, 'g': segs, 'st': stats, 'end': ends})
        item['dots'] = [[round(d[0] + dx, 1), round(d[1], 1)] for d in cl.get('dots', [])]
    item['sk'] = strokes
    item['k'] = BP['clamped'].get(chr(cp), {}).get('Black', 1.0)
    item['gap'] = FAIR.get(key, {}).get('min_gap')
    if key in RAW:
        a = inflections(RAW[key]['strokes']); b = inflections(FAIR[key]['strokes'])
        fair_raw[0] += a[0]; fair_raw[1] += a[1]; fair_new[0] += b[0]; fair_new[1] += b[1]
        item['infl'] = [round(1000 * a[0] / max(a[1], 1), 2), round(1000 * b[0] / max(b[1], 1), 2)]
    glyphs.append(item)

hist_bins = np.linspace(0.3, 1.0, 29)
def hist(v):
    h, _ = np.histogram(np.clip(v, 0.3, 0.999), bins=hist_bins); return (h / max(h.sum(), 1)).round(4).tolist()

out = {
    'glyphs': glyphs,
    'zones': {k: BP[k] for k in ('C0', 'C1', 'body_end', 'asc_end', 'H_body', 'H_asc', 'scale')},
    'masters': BP['masters'],
    'metrics': MET,
    'tension': {
        'tsehay_median': float(np.median(all_t)), 'tsehay_p25': float(np.percentile(all_t, 25)), 'tsehay_p75': float(np.percentile(all_t, 75)),
        'n': len(all_t), 'hist': hist(all_t), 'bins': hist_bins.round(3).tolist(),
    },
    'fairness': {'raw': round(1000 * fair_raw[0] / fair_raw[1], 2), 'fair': round(1000 * fair_new[0] / fair_new[1], 2),
                 'raw_segments': sum(len(s['segs']) for g in RAW.values() for s in g['strokes']),
                 'fair_segments': sum(len(s['segs']) for g in FAIR.values() for s in g['strokes'])},
    'qa': {'segments_regular': seg_total, 'clamped': len(BP['clamped']), 'glyph_count': len(glyphs)},
}
json.dump(out, open(f"{ROOT}/build/spec_data.json", "w"), separators=(',', ':'), ensure_ascii=False)
print(len(glyphs), 'glyphs', seg_total, 'segments', out['tension']['tsehay_median'], out['fairness'],
      round(os.path.getsize(f"{ROOT}/build/spec_data.json") / 1e6, 2), 'MB')

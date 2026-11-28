"""
02_extract_skeletons.py — recover the pen path (centerline) of every Ethiopic
glyph from Menbere Thin, as a clean graph of cubic Bézier strokes.

Pipeline per glyph
  1. rasterize Menbere wght=100 at 2 px/unit (own non-zero rasterizer)
  2. medial skeleton (skimage, Lee 1994) + Euclidean distance transform
     -> the distance at a skeleton pixel is the local half stroke width
  3. skeleton pixels -> graph (sknw): nodes = ends & junctions, edges = pixel chains
  4. graph cleanup
       - prune spurs: leaf branches shorter than ~1.7 × local radius are corner
         artefacts, not strokes
       - merge junction clusters closer than their radii
       - dissolve degree-2 nodes
  5. stroke assembly: at each junction, pair the incident branches whose
     tangents continue each other best (< 42° deviation) -> long pen strokes;
     unpaired branches terminate *into* the junction
  6. junction de-biasing: skeletons bend toward junction centres; we cut the
     last ~1.3 r of every branch at a junction and replace it by its tangent
  7. curve fitting: resample, gaussian smooth, detect corners (>55° turn
     within ±20 u), Schneider least-squares cubic fit (tol 3 u)
  8. geometry facts used later: free/junction end types, outward end tangents,
     minimum centre-to-centre gap between unrelated strokes (for weight
     clamping), sidebearings.
Output: build/skeletons.json
"""
import json, sys, math
import numpy as np
import networkx as nx
import sknw
from scipy import ndimage
from scipy.sparse import lil_matrix
from scipy.sparse.csgraph import dijkstra
from skimage.morphology import skeletonize
from fontTools.ttLib import TTFont
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import *

S = 2.0                      # px / unit
FONT = TTFont(ROOT + "/build/Menbere-100.ttf")
CMAP = FONT.getBestCmap()
RANGES = [(0x1200, 0x137F), (0x1380, 0x139F), (0x2D80, 0x2DDF), (0xAB00, 0xAB2F)]
CPS = [c for c in sorted(CMAP) if any(a <= c <= b for a, b in RANGES)]


def unit(v):
    n = np.linalg.norm(v); return v / n if n > 1e-9 else v


def poly_len(p):
    return float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum()) if len(p) > 1 else 0.0


def tangent_from(p, dist):
    """direction leaving p[0] measured over the first `dist` units"""
    acc = 0
    for i in range(1, len(p)):
        acc += np.linalg.norm(p[i] - p[i - 1])
        if acc >= dist:
            return unit(p[i] - p[0])
    return unit(p[-1] - p[0])


def trim_start(p, dist):
    """drop the first `dist` units of a polyline (keep at least 2 pts)"""
    acc = 0
    for i in range(1, len(p)):
        acc += np.linalg.norm(p[i] - p[i - 1])
        if acc >= dist:
            return p[i:] if len(p) - i >= 2 else p[-2:]
    return p[-2:]


def resample(p, step):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    if d[-1] < 1e-6:
        return p[:1]
    n = max(2, int(math.ceil(d[-1] / step)) + 1)
    s = np.linspace(0, d[-1], n)
    return np.c_[np.interp(s, d, p[:, 0]), np.interp(s, d, p[:, 1])]


def smooth(p, sigma, closed=False):
    if len(p) < 5:
        return p
    q = ndimage.gaussian_filter1d(p, sigma, axis=0, mode='wrap' if closed else 'nearest')
    if not closed:
        q[0], q[-1] = p[0], p[-1]
        # keep end directions: blend first/last few points back toward originals
        k = min(3, len(p) // 3)
        for i in range(1, k):
            a = i / k
            q[i] = a * q[i] + (1 - a) * p[i]; q[-1 - i] = a * q[-1 - i] + (1 - a) * p[-1 - i]
    return q


def corners(p, win_units=20, thresh=55, step=3.0):
    k = max(2, int(win_units / step))
    out = []
    ang = np.zeros(len(p))
    for i in range(k, len(p) - k):
        a = unit(p[i] - p[i - k]); b = unit(p[i + k] - p[i])
        ang[i] = math.degrees(math.acos(np.clip(a @ b, -1, 1)))
    i = k
    while i < len(p) - k:
        if ang[i] > thresh:
            j = i
            while j < len(p) - k and ang[j] > thresh:
                j += 1
            m = i + int(np.argmax(ang[i:j]))
            out.append(m); i = j
        else:
            i += 1
    return out


def fit_stroke(p, closed=False):
    """polyline (font units) -> list of cubic segments + indices of corner joints"""
    step = 3.0
    q = resample(p, step)
    if closed:
        q = smooth(q[:-1], 2.2, True); q = np.vstack([q, q[:1]])
    else:
        q = smooth(q, 2.2)
    cs = corners(q, step=step)
    cuts = [0] + cs + [len(q) - 1]
    segs, corner_joints = [], []
    for a, b in zip(cuts[:-1], cuts[1:]):
        piece = q[a:b + 1]
        if len(piece) < 2:
            continue
        fitted = fit_cubics(piece, 3.0)
        if segs:
            corner_joints.append(len(segs))
        segs += [tuple(np.array(x) for x in P) for P in fitted]
    return segs, corner_joints


def process(cp):
    gname = CMAP[cp]
    adv, lsb = FONT['hmtx'][gname]
    cs = glyph_contours(FONT, gname)
    if not cs:
        return None
    polys = flatten(cs, 24)
    allp = np.vstack(polys)
    pad = 30
    x0 = allp[:, 0].min() - pad; y1 = allp[:, 1].max() + pad
    W = int((allp[:, 0].max() + pad - x0) * S); H = int((y1 - allp[:, 1].min() + pad) * S)
    img = rasterize(polys, S, x0, y1, W, H)
    img = ndimage.binary_closing(img, iterations=1) | img
    dist = ndimage.distance_transform_edt(img) / S          # units
    ske = skeletonize(img, method='lee') > 0

    def to_font(rc):
        rc = np.atleast_2d(rc).astype(float)
        return np.c_[x0 + (rc[:, 1] + 0.5) / S, y1 - (rc[:, 0] + 0.5) / S]

    def rad_at(pt):
        c = int(round((pt[0] - x0) * S - 0.5)); r = int(round((y1 - pt[1]) * S - 0.5))
        r = min(max(r, 0), H - 1); c = min(max(c, 0), W - 1)
        return float(dist[r, c])

    g = sknw.build_sknw(ske.astype(np.uint16), multi=True, iso=True, ring=True, full=True)
    G = nx.MultiGraph()
    for n, d in g.nodes(data=True):
        pos = to_font(d['o'])[0]
        G.add_node(n, pos=pos, r=max(rad_at(pos), 1.0))
    for u, v, k, d in g.edges(keys=True, data=True):
        pts = to_font(d['pts'])
        # orient polyline from u to v
        pu = G.nodes[u]['pos']
        if np.linalg.norm(pts[0] - pu) > np.linalg.norm(pts[-1] - pu):
            pts = pts[::-1]
        pts = np.vstack([G.nodes[u]['pos'], pts, G.nodes[v]['pos']])
        G.add_edge(u, v, pts=pts)

    # dots / isolated blobs
    dots = []
    for comp in list(nx.connected_components(G)):
        sub = G.subgraph(comp)
        allpts = [d['pts'] for _, _, d in sub.edges(data=True)]
        ext = np.vstack(allpts) if allpts else np.array([sub.nodes[n]['pos'] for n in sub])
        rmax = max(sub.nodes[n]['r'] for n in sub)
        span = np.ptp(ext, axis=0).max() if len(ext) > 1 else 0
        if span < 2.6 * rmax + 8:
            c = ext.mean(axis=0)
            # use true ink bbox centre of this blob
            dots.append({'c': [float(c[0]), float(c[1])], 'r': float(rmax)})
            G.remove_nodes_from(comp)

    # --- spur pruning --------------------------------------------------
    def prune_once():
        changed = False
        for u, v, k, d in list(G.edges(keys=True, data=True)):
            if not G.has_edge(u, v, k) or u == v:
                continue
            for a, b in ((u, v), (v, u)):
                if G.degree(b) == 1 and G.degree(a) >= 3:
                    L = poly_len(d['pts'])
                    if L < 1.7 * G.nodes[a]['r'] + 6:
                        G.remove_edge(u, v, k); G.remove_node(b); changed = True
                        break
        return changed

    def dissolve_deg2():
        changed = True
        while changed:
            changed = False
            for n in list(G.nodes):
                if n not in G or G.degree(n) != 2:
                    continue
                es = list(G.edges(n, keys=True, data=True))
                if len(es) != 2:
                    continue  # self-loop ring node
                (_, a, ka, da), (_, b, kb, db) = es
                if a == n or b == n:
                    continue
                pa = da['pts']; pb = db['pts']
                if np.linalg.norm(pa[-1] - G.nodes[n]['pos']) > 1e-6: pa = pa[::-1]
                if np.linalg.norm(pb[0] - G.nodes[n]['pos']) > 1e-6: pb = pb[::-1]
                G.remove_node(n)
                G.add_edge(a, b, pts=np.vstack([pa, pb[1:]]))
                # polyline must start at a
                changed = True

    def merge_junctions():
        for u, v, k, d in list(G.edges(keys=True, data=True)):
            if u == v or u not in G or v not in G or not G.has_edge(u, v, k):
                continue
            if G.degree(u) >= 3 and G.degree(v) >= 3:
                if poly_len(d['pts']) < 0.9 * (G.nodes[u]['r'] + G.nodes[v]['r']):
                    pu, pv = G.nodes[u]['pos'], G.nodes[v]['pos']
                    mid = (pu + pv) / 2
                    G.remove_edge(u, v, k)
                    for (_, w, kk, dd) in list(G.edges(v, keys=True, data=True)):
                        pts = dd['pts']
                        if np.linalg.norm(pts[0] - pv) < np.linalg.norm(pts[-1] - pv):
                            pts = pts[::-1]
                        G.remove_edge(v, w, kk)
                        tgt = u if w != v else u
                        G.add_edge(w if w != v else u, u, pts=np.vstack([pts, mid]))
                    G.remove_node(v)
                    G.nodes[u]['pos'] = mid
                    G.nodes[u]['r'] = max(G.nodes[u]['r'], rad_at(mid))
                    return True
        return False

    for _ in range(6):
        a = prune_once(); dissolve_deg2(); b = merge_junctions(); dissolve_deg2()
        if not a and not b:
            break

    # --- stroke assembly ------------------------------------------------
    # half-edges: (edge id, end)  end=0 means polyline start is at node
    edges = []
    for u, v, k, d in G.edges(keys=True, data=True):
        pts = d['pts']
        if np.linalg.norm(pts[0] - G.nodes[u]['pos']) > np.linalg.norm(pts[0] - G.nodes[v]['pos']):
            u, v = v, u
        edges.append({'u': u, 'v': v, 'pts': pts})
    inc = {n: [] for n in G.nodes}
    for i, e in enumerate(edges):
        inc[e['u']].append((i, 0)); inc[e['v']].append((i, 1))

    def he_pts(he):
        i, end = he
        p = edges[i]['pts']
        return p if end == 0 else p[::-1]   # oriented away from the node

    pair = {}
    for n, hes in inc.items():
        if len(hes) < 2:
            continue
        r = G.nodes[n]['r']
        dirs = {he: tangent_from(trim_start(he_pts(he), 1.2 * r), 3.0 * r + 10) for he in hes}
        cands = []
        for i in range(len(hes)):
            for j in range(i + 1, len(hes)):
                a, b = hes[i], hes[j]
                dev = math.degrees(math.acos(np.clip(-dirs[a] @ dirs[b], -1, 1)))
                cands.append((dev, a, b))
        cands.sort(key=lambda x: x[0])
        used = set()
        thresh = 42 if len(hes) >= 3 else 180   # degree-2 ring nodes always continue
        for dev, a, b in cands:
            if dev > thresh or a in used or b in used:
                continue
            pair[a] = b; pair[b] = a; used |= {a, b}

    visited = set(); strokes = []
    for i0 in range(len(edges)):
        if i0 in visited:
            continue
        # walk backwards to a stroke start
        cur = (i0, 0); seen = {i0}
        closed = False
        while cur in pair:
            j = pair[cur]
            nxt = (j[0], 1 - j[1])
            if j[0] == i0:
                closed = True; break
            if j[0] in seen:
                closed = True; break
            seen.add(j[0]); cur = nxt
        # now cur is the starting half-edge (its node end is the stroke start)
        start_he = cur
        chain = []; he = start_he
        while True:
            i, end = he
            visited.add(i)
            p = edges[i]['pts'] if end == 0 else edges[i]['pts'][::-1]
            node_end = edges[i]['v'] if end == 0 else edges[i]['u']
            chain.append((p, node_end))
            far = (i, 1 - end)
            if far in pair:
                nx_he = pair[far]
                if nx_he[0] in visited:
                    break
                he = nx_he
            else:
                break
        start_node = edges[start_he[0]]['u'] if start_he[1] == 0 else edges[start_he[0]]['v']
        end_node = chain[-1][1]
        pts = chain[0][0]
        for p, _ in chain[1:]:
            pts = np.vstack([pts, p[1:]])
        is_closed = closed and start_node == end_node and G.degree(start_node) == 2
        strokes.append({'pts': pts, 'n0': start_node, 'n1': end_node, 'closed': is_closed})

    # --- end typing + junction de-biasing + extension to true ends -------
    out_strokes = []
    for s in strokes:
        p = s['pts']
        if s['closed']:
            segs, cj = fit_stroke(p, closed=True)
            out_strokes.append({'closed': True, 'segs': segs, 'corners': cj,
                                'r': float(np.median([rad_at(x) for x in p]))})
            continue
        ends = []
        for which, node in ((0, s['n0']), (1, s['n1'])):
            q = p if which == 0 else p[::-1]
            deg = G.degree(node)
            r = G.nodes[node]['r']
            if deg <= 1:
                # free end: skeleton stops ~r short of the ink end; extend along tangent
                t = tangent_from(q, min(18.0, poly_len(q) * 0.4))
                rr = rad_at(q[0])
                q = np.vstack([q[0] - t * rr, q])
                ends.append(('free', q))
            else:
                # junction end: replace distorted tail by its tangent, aim at node centre
                cut = min(1.3 * r, poly_len(q) * 0.35)
                qt = trim_start(q, cut)
                t = tangent_from(qt, min(3 * r + 10, poly_len(qt) * 0.5))
                # project node centre onto the tangent line -> straight continuation
                c = G.nodes[node]['pos']
                k = (c - qt[0]) @ (-t)
                k = max(k, 0.0)
                q = np.vstack([qt[0] - t * k, qt])
                ends.append(('junction', q))
            if which == 0:
                p = ends[-1][1]
            else:
                p = ends[-1][1][::-1]
        segs, cj = fit_stroke(p)
        if not segs:
            continue
        r_med = float(np.median([rad_at(x) for x in s['pts']]))
        out_strokes.append({'closed': False, 'segs': segs, 'corners': cj,
                            'start': ends[0][0], 'end': ends[1][0], 'r': r_med})

    # --- minimum gap between unrelated ink (centre-to-centre) -------------
    samples, owner = [], []
    for si, st in enumerate(out_strokes):
        for P in st['segs']:
            L = np.linalg.norm(np.diff([bez(P, t) for t in np.linspace(0, 1, 9)], axis=0), axis=1).sum()
            for t in np.linspace(0, 1, max(2, int(L / 7)), endpoint=False):
                samples.append(bez(P, t)); owner.append(si)
        if not st['closed']:
            samples.append(st['segs'][-1][3]); owner.append(si)
    for d in dots:
        samples.append(np.array(d['c'])); owner.append(-1 - len(samples))
    min_gap = None
    if len(samples) > 2:
        X = np.array(samples); n = len(X)
        D = np.linalg.norm(X[:, None] - X[None], axis=2)
        A = lil_matrix((n, n))
        for i in range(n - 1):
            if owner[i] == owner[i + 1] and D[i, i + 1] < 20:
                A[i, i + 1] = D[i, i + 1]
        # two samples "touch" if the straight line between them stays in ink
        I, J = np.where(np.triu(D < 40, 1))
        for i, j in zip(I, J):
            if A[i, j]:
                continue
            ts = np.linspace(0, 1, 9)
            seg = X[i][None] + ts[:, None] * (X[j] - X[i])[None]
            cc = np.clip(np.round((seg[:, 0] - x0) * S - 0.5).astype(int), 0, W - 1)
            rr = np.clip(np.round((y1 - seg[:, 1]) * S - 0.5).astype(int), 0, H - 1)
            if img[rr, cc].all():
                A[i, j] = D[i, j]
        geo = dijkstra(A.tocsr(), directed=False)
        mask = (geo > 2.6 * D + 30) & (D > 1e-6)
        if mask.any():
            min_gap = float(D[mask].min())

    gl = FONT['glyf'][gname]; gl.recalcBounds(FONT['glyf'])
    return {
        'cp': cp, 'char': chr(cp), 'name': f"uni{cp:04X}",
        'adv': adv, 'xMin': gl.xMin, 'xMax': gl.xMax, 'yMin': gl.yMin, 'yMax': gl.yMax,
        'strokes': [{**s, 'segs': [[list(map(float, pt)) for pt in P] for P in s['segs']]} for s in out_strokes],
        'dots': dots, 'min_gap': min_gap,
    }


if __name__ == '__main__':
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    res = {}
    todo = CPS if not only else [ord(c) for c in only[0]]
    for i, cp in enumerate(todo):
        try:
            r = process(cp)
            if r:
                res[f"{cp:04X}"] = r
        except Exception as e:
            print("FAIL", hex(cp), chr(cp), repr(e))
        if i % 50 == 0:
            print(i, len(todo), flush=True)
    out = ROOT + ("/build/skeletons.json" if not only else "/build/skeletons_test.json")
    json.dump(res, open(out, "w"))
    print("wrote", len(res), out)

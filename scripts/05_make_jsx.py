"""
05_make_jsx.py — write an Adobe Illustrator ExtendScript (.jsx) that draws every
Ethiopic glyph of Tsehay Slab, one artboard per glyph.

Layers created
  Guides            baseline, Ethiopic body line (= cap height), ascender line, advance box
  Skeleton          the pen centre-lines (Regular), open stroked paths — editable
  Thin/Regular/Black  filled outlines, overlaps already merged (skia-pathops)
  Labels            glyph name, character, Unicode, advance width
Outlines are true cubic Béziers (anchor + left/right direction handles), not polygons.
"""
import json, sys
import numpy as np
import ufoLib2
import pathops
from fontTools.pens.recordingPen import RecordingPen

ROOT = __import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
MASTERS = ["Thin", "Regular", "Black"]
ufos = {n: ufoLib2.Font.open(f"{ROOT}/build/TsehaySlab-{n}.ufo") for n in MASTERS}
CL = json.load(open(f"{ROOT}/build/centerlines.json"))
P = json.load(open(f"{ROOT}/analysis/build_params.json"))


def r1(v):
    return round(float(v), 1)


def union_contours(glyph, glyphset):
    path = pathops.Path()
    glyph.draw(path.getPen(glyphSet=glyphset))
    path.simplify(fix_winding=True, keep_starting_points=False)
    rec = RecordingPen(); path.draw(rec)
    out, cur, start = [], [], None
    last = None
    for op, args in rec.value:
        if op == 'moveTo':
            cur = []; start = last = args[0]
        elif op == 'lineTo':
            cur.append(('L', last, args[0])); last = args[0]
        elif op == 'curveTo':
            cur.append(('C', last, args[0], args[1], args[2])); last = args[2]
        elif op == 'qCurveTo':
            # pathops may emit quadratics: elevate
            offs, on = args[:-1], args[-1]
            for i, q1 in enumerate(offs):
                q2 = on if i == len(offs) - 1 else tuple((np.array(q1) + np.array(offs[i + 1])) / 2)
                q0 = np.array(last); q1a = np.array(q1); q2a = np.array(q2)
                cur.append(('C', last, tuple(q0 + 2 / 3 * (q1a - q0)), tuple(q2a + 2 / 3 * (q1a - q2a)), q2)); last = q2
        elif op in ('closePath', 'endPath'):
            if cur:
                if np.hypot(last[0] - start[0], last[1] - start[1]) > 1e-6:
                    cur.append(('L', last, start))
                out.append(cur)
            cur = []
    return out


def to_ai_points(segs):
    """closed list of segments -> [[ax,ay,lx,ly,rx,ry], ...] (Illustrator pathPoints)"""
    n = len(segs)
    pts = []
    for i, s in enumerate(segs):
        a = s[1]
        prev = segs[i - 1]
        left = prev[3] if prev[0] == 'C' else a          # incoming handle
        right = s[2] if s[0] == 'C' else a                # outgoing handle
        pts.append([r1(a[0]), r1(a[1]), r1(left[0]), r1(left[1]), r1(right[0]), r1(right[1])])
    return pts


def open_ai_points(segs):
    pts = []
    for i, Pp in enumerate(segs):
        a = Pp[0]
        left = segs[i - 1][2] if i > 0 else a
        pts.append([r1(a[0]), r1(a[1]), r1(left[0]), r1(left[1]), r1(Pp[1][0]), r1(Pp[1][1])])
    last = segs[-1]
    pts.append([r1(last[3][0]), r1(last[3][1]), r1(last[2][0]), r1(last[2][1]), r1(last[3][0]), r1(last[3][1])])
    return pts


def closed_center_points(segs):
    pts = []
    for i, Pp in enumerate(segs):
        a = Pp[0]; left = segs[i - 1][2]
        pts.append([r1(a[0]), r1(a[1]), r1(left[0]), r1(left[1]), r1(Pp[1][0]), r1(Pp[1][1])])
    return pts


glyphs = []
names = [g.name for g in ufos['Regular'] if g.unicodes and any(
    0x1200 <= u <= 0x139F or 0x2D80 <= u <= 0x2DDF or 0xAB00 <= u <= 0xAB2F for u in g.unicodes)]
names.sort(key=lambda n: ufos['Regular'][n].unicodes[0])
for name in names:
    cp = ufos['Regular'][name].unicodes[0]
    item = {'n': name, 'u': f"{cp:04X}", 'c': chr(cp), 'w': {}, 'o': {}}
    for m in MASTERS:
        gl = ufos[m][name]
        item['w'][m[0]] = gl.width
        item['o'][m[0]] = [to_ai_points(c) for c in union_contours(gl, ufos[m])]
    cl = CL.get(name, {}).get('Regular')
    if cl:
        dx = cl['dx']; sk = []
        for st in cl['strokes']:
            segs = [[(p[0] + dx, p[1]) for p in Pp] for Pp in st['segs']]
            sk.append({'c': 1 if st['closed'] else 0,
                       'p': closed_center_points(segs) if st['closed'] else open_ai_points(segs)})
        item['s'] = sk
    glyphs.append(item)

data = json.dumps(glyphs, ensure_ascii=True, separators=(',', ':'))
H_BODY = P['H_body']; H_ASC = P['H_asc']

jsx = r"""/*  TsehaySlab_AllGlyphs.jsx
    Draws every Ethiopic glyph of Tsehay Slab (Thin / Regular / Black masters + pen skeleton)
    into a new Illustrator document, one artboard per glyph.
    Run: Illustrator > File > Scripts > Other Script...  (drawing ~%(N)d glyphs takes a few minutes)

    Units: 1 font unit = SCALE pt.   Coordinates are Tsehay Slab design units (UPM 1000).
    Layers: Guides, Skeleton (Regular pen path), Thin, Regular, Black, Labels.
    Toggle what is drawn with the DRAW switches below; ONLY lets you draw a subset, e.g. "ሀሁሂሃሄህሆ".
*/
#target illustrator
(function () {
var SCALE = 0.45;              // 24 x 21 artboards must fit Illustrator's 16383 pt canvas
var DRAW = { Thin: true, Regular: true, Black: true, Skeleton: true, Guides: true, Labels: true };
var VISIBLE = { Thin: false, Regular: true, Black: false, Skeleton: true };
var ONLY = "";                 // e.g. "ሀሁ" — empty = all glyphs
var COLS = 24;
var CELL_W = 1150, CELL_H = 1500, BASE_Y = 420;   // font units
var H_BODY = %(HB)s, H_ASC = %(HA)s, DESC = -260;

var G = %(DATA)s;

if (ONLY !== "") {
    var keep = [];
    for (var i = 0; i < G.length; i++) if (ONLY.indexOf(G[i].c) >= 0) keep.push(G[i]);
    G = keep;
}
var rows = Math.ceil(G.length / COLS);
var doc = app.documents.add(DocumentColorSpace.RGB, CELL_W * SCALE, CELL_H * SCALE);
var R0 = doc.artboards[0].artboardRect;
var GX = (R0[0] + R0[2]) / 2 - COLS * CELL_W * SCALE / 2;      // centre the grid on the canvas
var GY = (R0[1] + R0[3]) / 2 + rows * CELL_H * SCALE / 2;

function rgb(r, g, b) { var c = new RGBColor(); c.red = r; c.green = g; c.blue = b; return c; }
var BLACK = rgb(0, 0, 0), RED = rgb(128, 128, 128), BLUE = rgb(150, 150, 150), GREY = rgb(200, 200, 200);   // black & white palette; skeleton in mid grey

function layer(name, visible) {
    var L = doc.layers.add(); L.name = name; L.visible = true; return L;
}
var Lg = layer("Guides"), Lb = layer("Black"), Lr = layer("Regular"), Lt = layer("Thin"),
    Ls = layer("Skeleton"), Ll = layer("Labels");
// remove the default empty layer
for (var k = doc.layers.length - 1; k >= 0; k--) {
    var nm = doc.layers[k].name;
    if (nm != "Guides" && nm != "Black" && nm != "Regular" && nm != "Thin" && nm != "Skeleton" && nm != "Labels" && doc.layers.length > 6)
        doc.layers[k].remove();
}

function cellOrigin(i) {
    var col = i %% COLS, row = Math.floor(i / COLS);
    return [GX + col * CELL_W * SCALE, GY - row * CELL_H * SCALE];   // top-left in pt
}
function P(ox, oy, x, y) { return [ox + x * SCALE, oy + (y + BASE_Y - CELL_H) * SCALE]; }

function drawBezier(container, pts, ox, oy, closed) {
    var path = container.pathItems.add();
    var anchors = [];
    for (var i = 0; i < pts.length; i++) anchors.push(P(ox, oy, pts[i][0], pts[i][1]));
    path.setEntirePath(anchors);
    for (var j = 0; j < pts.length; j++) {
        var pp = path.pathPoints[j];
        pp.leftDirection = P(ox, oy, pts[j][2], pts[j][3]);
        pp.rightDirection = P(ox, oy, pts[j][4], pts[j][5]);
        var lx = pts[j][2] - pts[j][0], ly = pts[j][3] - pts[j][1];
        var rx = pts[j][4] - pts[j][0], ry = pts[j][5] - pts[j][1];
        var ll = Math.sqrt(lx * lx + ly * ly), rl = Math.sqrt(rx * rx + ry * ry);
        var smooth = ll > 0.5 && rl > 0.5 && Math.abs(lx * ry - ly * rx) / (ll * rl) < 0.02 && (lx * rx + ly * ry) < 0;
        pp.pointType = smooth ? PointType.SMOOTH : PointType.CORNER;
    }
    path.closed = closed;
    return path;
}
function hline(L, ox, oy, x0, x1, y, col) {
    var p = L.pathItems.add();
    p.setEntirePath([P(ox, oy, x0, y), P(ox, oy, x1, y)]);
    p.filled = false; p.stroked = true; p.strokeWidth = 0.5; p.strokeColor = col;
}

for (var i = 0; i < G.length; i++) {
    var g = G[i];
    var o = cellOrigin(i), ox = o[0] + 80 * SCALE, oy = o[1];
    var adv = g.w.R;
    if (i === 0) doc.artboards[0].artboardRect = [o[0], o[1], o[0] + CELL_W * SCALE, o[1] - CELL_H * SCALE];
    else doc.artboards.add([o[0], o[1], o[0] + CELL_W * SCALE, o[1] - CELL_H * SCALE]);
    doc.artboards[i].name = g.n + "_" + g.u;

    if (DRAW.Guides) {
        var grp = Lg.groupItems.add(); grp.name = g.n + " guides";
        hline(grp, ox, oy, -40, Math.max(adv, 200) + 40, 0, GREY);
        hline(grp, ox, oy, -40, Math.max(adv, 200) + 40, H_BODY, GREY);
        hline(grp, ox, oy, -40, Math.max(adv, 200) + 40, H_ASC, GREY);
        hline(grp, ox, oy, -40, Math.max(adv, 200) + 40, DESC, GREY);
        var box = grp.pathItems.add();
        box.setEntirePath([P(ox, oy, 0, DESC), P(ox, oy, 0, H_ASC + 120)]);
        box.filled = false; box.stroked = true; box.strokeWidth = 0.5; box.strokeColor = BLUE;
        var box2 = grp.pathItems.add();
        box2.setEntirePath([P(ox, oy, adv, DESC), P(ox, oy, adv, H_ASC + 120)]);
        box2.filled = false; box2.stroked = true; box2.strokeWidth = 0.5; box2.strokeColor = BLUE;
    }
    var W = [["Thin", "T", Lt], ["Regular", "R", Lr], ["Black", "B", Lb]];
    for (var w = 0; w < W.length; w++) {
        if (!DRAW[W[w][0]]) continue;
        var cs = g.o[W[w][1]];
        if (!cs || cs.length === 0) continue;
        var cp = W[w][2].compoundPathItems.add(); cp.name = g.n + " " + W[w][0];
        for (var c = 0; c < cs.length; c++) drawBezier(cp, cs[c], ox, oy, true);
        for (var q = 0; q < cp.pathItems.length; q++) {
            cp.pathItems[q].filled = true; cp.pathItems[q].fillColor = BLACK;
            cp.pathItems[q].stroked = false; cp.pathItems[q].evenodd = true;
        }
    }
    if (DRAW.Skeleton && g.s) {
        var sg = Ls.groupItems.add(); sg.name = g.n + " skeleton";
        for (var s = 0; s < g.s.length; s++) {
            var sp = drawBezier(sg, g.s[s].p, ox, oy, g.s[s].c == 1);
            sp.filled = false; sp.stroked = true; sp.strokeColor = RED; sp.strokeWidth = 1;
        }
    }
    if (DRAW.Labels) {
        var t = Ll.textFrames.add();
        t.contents = g.n + "   U+" + g.u + "   adv " + g.w.T + " / " + g.w.R + " / " + g.w.B;
        t.position = [o[0] + 20, o[1] - 20];
        t.textRange.characterAttributes.size = 18;
    }
}
Lt.visible = VISIBLE.Thin; Lr.visible = VISIBLE.Regular; Lb.visible = VISIBLE.Black; Ls.visible = VISIBLE.Skeleton;
alert("Tsehay Slab: drew " + G.length + " glyphs on " + doc.artboards.length + " artboards.\nToggle the Thin / Regular / Black layers to compare weights.");
})();
""" % {'DATA': data, 'N': len(glyphs), 'HB': H_BODY, 'HA': H_ASC}

out = f"{ROOT}/out/illustrator/TsehaySlab_AllGlyphs.jsx"
import os
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w", encoding="utf-8-sig").write(jsx)
print(out, len(glyphs), "glyphs", round(len(jsx) / 1e6, 2), "MB")

"""viz_skeletons.py — debug sheet: source glyph (grey) + fitted strokes (colour)."""
import json, sys
import numpy as np
from PIL import Image, ImageDraw
from fontTools.ttLib import TTFont
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import *

src = sys.argv[1]; out = sys.argv[2]
chars = sys.argv[3] if len(sys.argv) > 3 else None
sk = json.load(open(src))
F = TTFont(ROOT + "/build/Menbere-100.ttf"); cmap = F.getBestCmap()
keys = [f"{ord(c):04X}" for c in chars] if chars else list(sk)
keys = [k for k in keys if k in sk]
cell = 150; sc = cell / 1150.0; cols = 12
rows = (len(keys) + cols - 1) // cols
im = Image.new("RGB", (cols * cell, rows * cell), "white"); dr = ImageDraw.Draw(im)
COL = [(220, 30, 30), (30, 120, 220), (20, 160, 60), (200, 120, 0), (150, 40, 180), (0, 150, 150)]
for i, k in enumerate(keys):
    g = sk[k]; ox = (i % cols) * cell + 10; oy = (i // cols) * cell + cell - 30
    T = lambda p: (ox + p[0] * sc, oy - p[1] * sc)
    for poly in flatten(glyph_contours(F, cmap[g['cp']]), 8):
        dr.polygon([T(p) for p in poly], fill=(215, 215, 215))
    for si, s in enumerate(g['strokes']):
        c = COL[si % len(COL)]
        for P in s['segs']:
            P = [np.array(x) for x in P]
            pts = [T(bez(P, t)) for t in np.linspace(0, 1, 12)]
            dr.line(pts, fill=c, width=2)
            dr.ellipse([T(P[0])[0] - 1.5, T(P[0])[1] - 1.5, T(P[0])[0] + 1.5, T(P[0])[1] + 1.5], fill=(0, 0, 0))
        if not s['closed']:
            for e, P in (('start', s['segs'][0][0]), ('end', s['segs'][-1][3])):
                x, y = T(P); rr = 3
                if s[e] == 'free':
                    dr.rectangle([x - rr, y - rr, x + rr, y + rr], outline=c)
    for d in g['dots']:
        x, y = T(d['c']); dr.ellipse([x - 4, y - 4, x + 4, y + 4], outline=(0, 0, 0))
    dr.text((ox, oy + 8), f"{k} {g.get('min_gap') and int(g['min_gap'])}", fill=(0, 0, 0))
im.save(out); print(out, im.size)

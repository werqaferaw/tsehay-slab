"""viz_ufo.py — render glyphs from the three UFO masters (non-zero fill) to a PNG sheet."""
import sys
import numpy as np, ufoLib2
from PIL import Image
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import rasterize, bez, ROOT

def glyph_polys(gl):
    polys = []
    for c in gl.contours:
        pts = list(c.points)
        # rotate so list starts after an on-curve point
        i0 = next(i for i, p in enumerate(pts) if p.type)
        pts = pts[i0 + 1:] + pts[:i0 + 1]
        cur = [np.array([pts[-1].x, pts[-1].y])]; buf = []
        for p in pts:
            if p.type is None:
                buf.append(np.array([p.x, p.y])); continue
            q = np.array([p.x, p.y])
            if p.type == 'curve' and len(buf) == 2:
                P = (cur[-1], buf[0], buf[1], q)
                cur += [bez(P, t) for t in np.linspace(0, 1, 10)[1:]]
            else:
                cur.append(q)
            buf = []
        polys.append(np.array(cur))
    return polys

def render_line(ufo, text, size=64, pad=10):
    sc = size / 1000.0
    x = pad; polys = []
    for ch in text:
        name = next((g.name for g in ufo if ord(ch) in g.unicodes), None)
        if name is None: continue
        gl = ufo[name]
        for P in glyph_polys(gl):
            polys.append(P + np.array([x / sc, 0]))
        x += gl.width * sc
    W = int(x + pad); H = int(size * 1.45)
    img = rasterize(polys, sc, 0, 1050, W, H) if polys else np.zeros((H, W), bool)
    return Image.fromarray((~img * 255).astype(np.uint8))

if __name__ == '__main__':
    text = sys.argv[1]; out = sys.argv[2]; size = int(sys.argv[3]) if len(sys.argv) > 3 else 64
    ims = [render_line(ufoLib2.Font.open(ROOT + f"/build/TsehaySlab-{n}.ufo"), text, size) for n in ("Thin", "Regular", "Black")]
    W = max(i.width for i in ims); H = sum(i.height for i in ims)
    sheet = Image.new("L", (W, H), 255); y = 0
    for i in ims: sheet.paste(i, (0, y)); y += i.height
    sheet.save(out); print(out, sheet.size)

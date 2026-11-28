"""check_specks.py — QA: find pinholes (tiny enclosed white areas) in every Ethiopic glyph of each master."""
import sys; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np, ufoLib2
from viz_ufo import glyph_polys
from common import rasterize, ROOT
from scipy import ndimage
import importlib.util; sys.argv=[sys.argv[0]]
spec=importlib.util.spec_from_file_location('bm',ROOT + "/scripts/03_build_masters.py"); bm=importlib.util.module_from_spec(spec); spec.loader.exec_module(bm); exact_holes=bm.exact_holes
for n in ("Thin","Regular","Black"):
    bad=[]
    u=ufoLib2.Font.open(ROOT + f'/build/TsehaySlab-{n}.ufo')
    for gl in u:
        if not gl.unicodes or gl.unicodes[0] < 0x1200: continue
        polys=glyph_polys(gl)
        if not polys: continue
        specks=[round(a,1) for q,e,a in exact_holes(polys) if a<60]
        if specks: bad.append((chr(gl.unicodes[0]),specks))
    print(n, len(bad), bad[:25])

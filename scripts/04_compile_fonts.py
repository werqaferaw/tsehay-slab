"""
04_compile_fonts.py — compile the designspace with fontmake.

  out/variable/TsehaySlab[wght].ttf   variable TrueType, wght 100–900
  out/variable/TsehaySlab[wght].woff2 web version
  out/static/otf/*.otf                9 static CFF instances (overlaps removed)
  out/static/ttf/*.ttf                9 static TrueType instances (overlaps removed)

The variable font keeps overlapping contours (needed for interpolation) and gets
the OVERLAP_SIMPLE flag on every glyph so macOS/CoreText renders overlaps
without anti-aliasing seams.
"""
import subprocess, glob, os, shutil, sys
from fontTools.ttLib import TTFont
sys_path = __import__('os').path.dirname(__import__('os').path.abspath(__file__))
__import__('sys').path.insert(0, sys_path)
from fix_unhinted import fix_unhinted
from fontTools.ttLib.tables._g_l_y_f import OVERLAP_COMPOUND
OVERLAP_SIMPLE = 0x40  # glyf simple-glyph flag bit 6

ROOT = __import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
DS = f"{ROOT}/build/TsehaySlab.designspace"
OUT = f"{ROOT}/out"


def run(cmd):
    print("+", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-4000:], r.stderr[-4000:]); sys.exit(1)


shutil.rmtree(OUT, ignore_errors=True)
os.makedirs(f"{OUT}/variable"); os.makedirs(f"{OUT}/static")

which = sys.argv[1:] or ["variable", "static"]
if "variable" in which:
    run(["fontmake", "-m", DS, "-o", "variable", "--output-path", f"{OUT}/variable/TsehaySlab[wght].ttf",
         "--no-production-names"])
    vf = f"{OUT}/variable/TsehaySlab[wght].ttf"
    f = TTFont(vf)
    glyf = f['glyf']
    for name in f.getGlyphOrder():
        g = glyf[name]
        if g.isComposite():
            g.components[0].flags |= OVERLAP_COMPOUND
        elif g.numberOfContours > 0:
            g.flags[0] |= OVERLAP_SIMPLE
    f.save(vf)
    fix_unhinted(vf)
    f = TTFont(vf)
    f.flavor = "woff2"; f.save(vf.replace(".ttf", ".woff2"))

if "static" in which:
    for fmt in ("otf", "ttf"):
        run(["fontmake", "-m", DS, "-i", "-o", fmt, "--output-dir", f"{OUT}/static/{fmt}",
             "--overlaps-backend", "pathops", "--no-production-names"])
    for p in glob.glob(f"{OUT}/static/ttf/*.ttf"):
        fix_unhinted(p)
print("\n".join(sorted(glob.glob(f"{OUT}/**/*.*", recursive=True))))

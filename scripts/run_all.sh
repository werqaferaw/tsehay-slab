#!/usr/bin/env bash
# Rebuild Tsehay Slab from scratch.
#   pip install -r requirements.txt
# Menbere[wght].ttf and Bitter[wght].ttf (Google Fonts, OFL) live in src_fonts/ (override with TSEHAY_SRC).
set -e
cd "$(dirname "$0")/.."
python3 - <<'PY'
from fontTools.ttLib import TTFont
from fontTools.varLib import instancer
import os
os.makedirs("build", exist_ok=True)
for fn, ws in (("Menbere[wght].ttf", (100, 250, 400, 700)), ("Bitter[wght].ttf", (100, 400, 900))):
    for w in ws:
        f = TTFont(os.environ.get("TSEHAY_SRC", "src_fonts") + "/" + fn)
        instancer.instantiateVariableFont(f, {"wght": w}).save(f"build/{fn.split('[')[0]}-{w}.ttf")
PY
python3 scripts/01_analyze_sources.py      # measure both parents      -> analysis/metrics.json
python3 scripts/02_extract_skeletons.py    # Menbere Thin -> pen paths  -> build/skeletons.json
python3 scripts/02b_fair_skeletons.py      # curve fairing             -> build/skeletons_fair.json
python3 scripts/03_build_masters.py        # slab construction         -> build/*.ufo + .designspace
python3 scripts/04_compile_fonts.py        # fontmake                  -> out/variable, out/static
python3 scripts/05_make_jsx.py             # Illustrator script        -> out/illustrator/*.jsx
python3 scripts/09_make_ai.py              # whole-font Illustrator file + SVGs -> out/illustrator/*.ai, out/svg/
python3 scripts/06_specimen.py             # specimen                  -> out/specimen
python3 scripts/07_spec_data.py            # per-curve maths           -> build/spec_data.json
python3 scripts/08_build_spec.py           # specification page        -> out/spec/TsehaySlab_Spec.html
python3 scripts/check_specks.py            # QA: pinholes per master

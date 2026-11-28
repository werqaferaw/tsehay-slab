"""08_build_spec.py — assemble the specification page: template + embedded
Tsehay Slab (woff2, base64) + spec_data.json  ->  out/spec/TsehaySlab_Spec.html"""
import base64, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tpl = open(f"{ROOT}/scripts/spec_template.html", encoding="utf-8").read()
font = base64.b64encode(open(f"{ROOT}/out/variable/TsehaySlab[wght].woff2", "rb").read()).decode()
data = open(f"{ROOT}/build/spec_data.json", encoding="utf-8").read().replace("</", "<\\/")
html = tpl.replace("__FONT_B64__", font).replace("__DATA__", data)
os.makedirs(f"{ROOT}/out/spec", exist_ok=True)
out = f"{ROOT}/out/spec/TsehaySlab_Spec.html"
open(out, "w", encoding="utf-8").write(html)
print(out, round(len(html.encode()) / 1e6, 2), "MB")

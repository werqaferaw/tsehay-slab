"""
06_specimen.py — render a type specimen of the compiled variable font with
FreeType (via Pillow), at named and in-between weights (interpolation check).
Output: out/specimen/TsehaySlab_specimen.png (+ PDF)
"""
from PIL import Image, ImageDraw, ImageFont
import os

ROOT = __import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
VF = f"{ROOT}/out/variable/TsehaySlab[wght].ttf"
OUT = f"{ROOT}/out/specimen"
os.makedirs(OUT, exist_ok=True)

BASES = "ሀለሐመሠረሰሸቀበቨተቸኀነኘአከኸወዐዘዠየደጀገጠጨጰጸፀፈፐ"
TEXT = "ሁሉም የሰው ልጆች ሲወለዱ ነጻና በክብርና በመብትም እኩልነት ያላቸው ናቸው። የተፈጥሮ ማስተዋልና ሕሊና ስላላቸው አንዱ ሌላውን በወንድማማችነት መንፈስ መመልከት ይገባዋል።"
INK = (0, 0, 0); PAPER = (255, 255, 255); ACC = (0, 0, 0); GREY = (110, 110, 110)
GRAPHITE = (0, 0, 0); LEAF = (255, 255, 255)


def font(size, w):
    f = ImageFont.truetype(VF, size, layout_engine=ImageFont.Layout.BASIC)
    f.set_variation_by_axes([w])
    return f


def label_font(size):
    return font(size, 500)


W = 2400
im = Image.new("RGB", (W, 6200), PAPER); d = ImageDraw.Draw(im)
d.rectangle([0, 0, W, 760], fill=GRAPHITE)
y = 80
d.text((100, y), "Tsehay Slab", font=font(150, 800), fill=(255, 255, 255)); y += 190
d.text((104, y), "Ethiopic slab serif  ·  variable wght 100–900  ·  free & open source (OFL)",
       font=label_font(34), fill=(180, 180, 180)); y += 90
d.text((100, y), "ፀሐይ ሰላም", font=font(250, 760), fill=LEAF); y += 410

# weight waterfall incl. non-master weights
for w in (100, 200, 300, 400, 500, 600, 700, 800, 900, 250, 650):
    d.text((100, y + 20), f"{w}", font=label_font(28), fill=GREY)
    d.text((220, y), "ሀሁሂሃሄህሆ ለሉሊላሌልሎ ቀቁቂቃቄቅቆ  Tsehay", font=font(86, w), fill=INK)
    y += 118
y += 40

# fidel chart, Regular
d.text((100, y), "Fidel — 34 families × 8 orders (1st–7th orders + wa)", font=label_font(36), fill=ACC); y += 70
fs = font(62, 400); cw = 128; ch = 92
from fontTools.ttLib import TTFont
CMAP = TTFont(VF).getBestCmap()
for i, b in enumerate(BASES):
    col = i % 2; row = i // 2
    x0 = 100 + col * 1140; yy = y + row * ch
    for k in range(8):
        c = chr(ord(b) + k)
        if ord(c) not in CMAP:
            continue
        d.text((x0 + k * cw, yy), c, font=fs, fill=INK)
y += 17 * ch + 50

# labiovelars, numerals, punctuation
d.text((100, y), "Labiovelars · numerals · punctuation", font=label_font(36), fill=ACC); y += 70
extra = "ቈቊቋቌቍ ኈኊኋኌኍ ኰኲኳኴኵ ጐጒጓጔጕ"
d.text((100, y), extra, font=font(64, 400), fill=INK); y += 100
d.text((100, y), "፩፪፫፬፭፮፯፰፱፲፳፴፵፶፷፸፹፺፻፼", font=font(64, 400), fill=INK); y += 100
d.text((100, y), "፡ ። ፣ ፤ ፥ ፦ ፧ ፨ ፠  — mixed: Addis Ababa 2026 (ቁ. 12)", font=font(64, 400), fill=INK); y += 140

# running text at three weights
for w, size in ((300, 46), (400, 46), (700, 46)):
    d.text((100, y), f"wght {w}", font=label_font(26), fill=GREY); y += 40
    words = TEXT.split(" "); line = ""; f = font(size, w)
    for wd in words:
        test = (line + " " + wd).strip()
        if d.textlength(test, font=f) > W - 200:
            d.text((100, y), line, font=f, fill=INK); y += int(size * 1.7); line = wd
        else:
            line = test
    d.text((100, y), line, font=f, fill=INK); y += int(size * 1.7) + 30

# Black display
d.text((100, y), "ኢትዮጵያ", font=font(260, 900), fill=INK); y += 340
im = im.crop((0, 0, W, y + 40))
im.save(f"{OUT}/TsehaySlab_specimen.png")
im.save(f"{OUT}/TsehaySlab_specimen.pdf", resolution=200)
print(im.size)

# Tsehay Slab · ፀሐይ

<p align="center"><img src="documentation/cover.jpg" width="540" alt="Tsehay Slab cover poster, set in Tsehay Slab: ጸሐይ፡ ስላብ — ፀሐይ ስትወጣ ዓለም ይነቃል፤ እናት ስትኖር ቤት ይሞቃል።"></p>

**Specification and specimen:** https://werqaferaw.github.io/tsehay-slab/

**Tsehay Slab** (ፀሐይ, “sun”) is a free and open-source Ethiopic slab serif with a
variable weight axis from Thin (100) to Black (900).

* **495 Ethiopic glyphs:**
  * all 34 Amharic families in the 7 vowel orders, plus the *wa* forms;
  * the labiovelars, Ethiopic numerals and punctuation;
  * Ethiopic Supplement, Extended and Extended-A.
* **Latin** for mixed text (from Bitter).
* **Formats:** one variable font, 9 static weights (OTF and TTF), and a WOFF2 web font.
* **License:** SIL Open Font License 1.1, free for personal and commercial use.

![Specimen](documentation/TsehaySlab_specimen.png)

## Where the letters come from
* The pen paths of the Ethiopic letters were traced from **Menbere** (Aleme Tadesse,
  Sorkin Type).
* The way the pen is shaped was measured on the Latin slab serif **Bitter** (Sol Matas)
  and applied to those paths: stroke weight, contrast, curve tension, overshoot and
  bracketed slab serifs.

Both parent fonts are OFL 1.1. Every formula is documented in
`documentation/TsehaySlab_Spec.html`, along with the control points, tension and
curvature of every one of the 9,090 skeleton curve segments.

## Repository layout
| Path | What it is |
|---|---|
| `fonts/variable/TsehaySlab[wght].ttf` | Variable font, wght 100–900 |
| `fonts/ttf/`, `fonts/otf/` | Static Thin, ExtraLight, Light, Regular, Medium, SemiBold, Bold, ExtraBold, Black |
| `fonts/webfonts/TsehaySlab[wght].woff2` | Variable web font |
| `illustrator/TsehaySlab_AllGlyphs.ai` | The whole font in one Illustrator file (see below) |
| `illustrator/TsehaySlab_AllGlyphs.jsx` | Illustrator script: one artboard per glyph, with weight and skeleton layers |
| `svg/Thin`, `svg/Regular`, `svg/Black` | One SVG per glyph per weight |
| `sources/` | UFO masters (Thin, Regular, Black) and the `.designspace` |
| `src_fonts/` | The two parent fonts and their licenses (needed to rebuild) |
| `scripts/` | The full Python build pipeline |
| `documentation/` | Specification, specimen, design notes, measurements |

## Using the font
**Desktop.** Install `fonts/variable/TsehaySlab[wght].ttf`, or the static fonts if
your software doesn't support variable fonts. In Illustrator, InDesign or Figma,
choose *Tsehay Slab*. Then use the weight slider, or pick a named weight.

**Web.**
```css
@font-face {
  font-family: "Tsehay Slab";
  src: url("TsehaySlab[wght].woff2") format("woff2");
  font-weight: 100 900;
}
body { font-family: "Tsehay Slab", serif; font-weight: 400; }
```

## The Illustrator file
Open `illustrator/TsehaySlab_AllGlyphs.ai` with File › Open. It holds:

* all 495 glyphs in Thin, Regular and Black, side by side;
* a construction sheet: the Regular outlines with their pen skeletons, on-curve
  points and handles;
* the full fidel chart and the key measurements.

Every glyph is a single compound path standing on a drawn baseline and body line,
labelled with its glyph name and code point. The artboard is at 0.16 pt per font
unit; scale it by 625 % for 1 unit = 1 pt.

The file is PDF-based, the same container Illustrator writes. If you want a
separate artboard per glyph with Thin, Regular, Black and skeleton layers, run
`illustrator/TsehaySlab_AllGlyphs.jsx` via File › Scripts › Other Script…

## Building from source
```
pip install -r requirements.txt
bash scripts/run_all.sh
```
The pipeline goes from source measurement to skeleton extraction, fairing, the
masters, the fonts, the Illustrator files, the specimen and the specification.
`scripts/run_all.sh` lists each step.

## Quality checks
* **Font Bakery (universal profile):** 0 failures on the variable font and on the
  static TTF and OTF families.
* **Masters:** all three interpolate with 0 incompatible glyphs.
* **Pinholes:** 0 in Thin and Regular; 1 sub-pixel speck in Black (ፋ).

## Known limits and how to help
* No kerning yet.
* The combining marks U+135D–135F sit at a fixed offset; there is no mark attachment.
* 144 glyphs are drawn lighter in Black to keep their counters open. They are listed
  in the specification and are the best place to start a hand-drawing pass.

Contributions are welcome. Add yourself to `CONTRIBUTORS.txt`, describe your change
in `FONTLOG.txt`, and keep everything under the OFL.

## License
This Font Software is licensed under the SIL Open Font License, Version 1.1 (see
`OFL.txt`). It is also available with a FAQ at https://openfontlicense.org.

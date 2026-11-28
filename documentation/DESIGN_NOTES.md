# Tsehay Slab: construction notes

This is the short text version. `documentation/TsehaySlab_Spec.html` has every formula
with live values and charts, plus the curve atlas.

## Parents
* **Menbere** (Aleme Tadesse, Sorkin Type; OFL) gives where the pen goes. Its Thin master is traced into cubic centre-lines.
* **Bitter** (Sol Matas; OFL) gives how the pen is shaped: stem and hairline per weight, overshoot, slab serif size and bracket, curve tension.

## Pipeline
| Step | Script | Result |
|---|---|---|
| Measure both parents | `01_analyze_sources.py` | `analysis/metrics.json` |
| Trace Menbere Thin to a pen skeleton | `02_extract_skeletons.py` | raster → medial axis → graph → strokes → Schneider fit |
| Fair the skeleton | `02b_fair_skeletons.py` | σ = 5 u smoothing, on-curve points at extrema, exact straights |
| Build masters | `03_build_masters.py` | Thin / Regular / Black UFOs, 0 incompatible glyphs |
| Compile | `04_compile_fonts.py` | variable TTF/WOFF2, 9 OTF + 9 TTF |
| Illustrator | `05_make_jsx.py` | `TsehaySlab_AllGlyphs.jsx` |
| Specimen, spec | `06`, `07`, `08` | PNG/PDF specimen, HTML specification |

## The twelve rules
| | Rule | Formula / value |
|---|---|---|
| E1 | Scale | s = 698 / (C₁ + r) = 698 / (713.7 + 29.1) ≈ 0.940. The Ethiopic body sits on Bitter's cap height. |
| E2 | Vertical remap | y′ = Y₀ + (y − C₀)(Y₁ − Y₀)/(C₁ − C₀), with Y₀ = w_h/2 − ov and Y₁ = 698 − w_h/2 + ov. |
| E3 | Widening | x′ = c + (x − c)·[1 + ½(w_v − w_v,Thin)/max(W, 150)] |
| E4 | Contrast | w(θ) = w_h + (w_v − w_h)·\|sin θ\|^1.2. Stems are 22.1 / 83.3 / 179.1 and hairlines 20.9 / 63.5 / 129.9. |
| E5 | Fairing | Gaussian σ = 5 u along arc length, split at ẋ = 0 or ẏ = 0, Schneider fit with tolerance 2.5 u. Straight if within 2 u, exact if within 3° of an axis. Inflections fall 3.82 → 2.67 per 1000 u. |
| E6 | Tension | τ = handle ÷ distance to the tangent intersection; τ′ = ½ τ_Menbere + ½ · 0.612. Final median is 0.608 on curves turning ≥ 15°. |
| E7 | Offset | One cubic per side per segment. End points and tangents are fixed, and the two handle lengths are solved by least squares against 11 samples of C(t) + n(t)·w/2. |
| E8 | Joints | Mitre m = 2(n_a + n_b)/‖n_a + n_b‖², capped at ‖m‖ ≤ 2.0. Junction overlap is 0.42 w. |
| E9 | Terminals | Within 30° of vertical → horizontal cut; within 30° of horizontal → vertical cut; otherwise square to the stroke. |
| E10 | Serifs | Foot slab and left top flag from Bitter. Overhang = min(0.75 o_Bitter, 0.42 × free space). |
| E11 | Counters | k = min(1, gap / 1.35 w_v). Black counters must keep ≥ 22% of their Regular area, with k ≥ 0.7. This affects 144 glyphs. |
| E12 | Interpolation | Linear between masters at 100 / 400 / 900. Pinhole patches are recorded on the skeleton so their structure is identical in every master. |

## QA
* 0 incompatible glyphs across the three masters.
* Pinholes: Thin 0, Regular 0, Black 1 speck of 2.2 u² (ፋ).
* Static fonts match the variable font at the same weights.
* Open items: kerning, and mark attachment for U+135D–135F.

# Zero-oracle screening for hot forging

**Zheming Li** (1) and **Zewei Li** (1,2,\*)

1. Shouning Jiuding Machinery Co., Ltd., Ningde, Fujian, China
2. Faculty of Business Administration, University of Macau, Macau SAR, China

\* Corresponding author

[Read the paper](paper/main.pdf) · [Explore the industrial baseline](baseline/README.md) · [Replay the experiments](REPRODUCIBILITY.md) · [GitHub repository](https://github.com/xavierlee8514/hot-forging-replication)

The study asks which stock and placement errors can be detected before the final thin-flash stage of forging an asymmetric three-way valve body. Two independent smoothed particle hydrodynamics (SPH) screens use CAD geometry and press ratings to evaluate bulk filling at die gaps of at least 5 mm. A pass advances the candidate to coupled DEFORM-3D verification.

## From round bar to valve body

The [four-station animation](baseline/animations/full_4stage_1A_1B_S2_S3.mp4) follows upsetting, V-bending, closed-die preforming and finishing. Compare the [cold forging](baseline/deform_renders/s3_cold_top_isometric.png) with the [hot temperature field](baseline/deform_renders/s3_hot_temperature_field.png). In [Figure 2](paper/figures/fig2_baseline_part_and_deform.pdf), the central 90 mm of the junction accounts for 42.1% of the sealed finishing cavity.

The [baseline index](baseline/README.md) links all [13 STEP models](baseline/cad_step/), [five MP4s](baseline/animations/), [five PNGs](baseline/deform_renders/) and [two JSON readbacks](baseline/data/). The industrial route starts with Ø90 × 215 mm round stock. The two screening suites start independently and retain their original experiment IDs.

| Manufacturing stage | Nominal input and three fault controls | Result against designed labels |
| --- | --- | --- |
| [I · Preforming, S1 → S2](paper/figures/fig7_stage1_preform_s1_to_s2.pdf) · Exp. 3C | Analytical Ø85 × 250 mm V-bent bar, underweight bar, straight bar, overweight bar | **Conditional Pass**. Thresholds calibrated on these four cases separate all four. |
| [II · Finishing, S2 → S3](paper/figures/fig8_stage2_finish_s2_to_s3.pdf) · Exp. 3B v3 | CAD-derived S2 preform, underweight preform, 18 mm offset, overweight preform | **4/4 agreement** with [pre-locked limits](data/exp3b_v3_s2_to_s3/exp3b_v3_frozen_gates.json). |

[![Preforming and finishing reference geometry with the S3 trajectory](paper/figures/fig2_baseline_part_and_deform.png)](paper/figures/fig2_baseline_part_and_deform.pdf)

The [simulation surfaces](geometry/) are available as NPZ arrays and STL meshes. Inspect the [upper S2](geometry/S2_UP_clean.stl), [lower S2](geometry/S2_LO_clean.stl), [upper S3](geometry/UPPER_clean.stl) and [lower S3](geometry/LOWER_clean.stl) dies alongside the solid STEP models.

## Local replay

Use Python 3.12 in a writable checkout. Run the commands from the repository root. The following commands run offline after dependency installation.

~~~sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests -v
python -B src/rd_preflight_gate.py --script src/l1_sph_scrap_screener.py
python -B data/synthetic_demo/demo.py
python -B scripts/reproduce_all_figures.py
~~~

After installation, [the single-command runner](scripts/replay.py) executes the same checks with `python -B scripts/replay.py`. It stops on the first failing command.

The [synthetic example](data/synthetic_demo/demo.py) integrates a 2,000 mm³ half-cavity and checks opposite decisions at 80% and 50% fill. The figure script regenerates [eight figures](paper/figures/) as PDF, SVG and 600 dpi PNG. PyMuPDF checks for clipped or overlapping text and enforces an effective minimum of 8.0 pt at manuscript width, raised to 8.2 pt for Figures 7 and 8.

The script validates the [seven paired loads](data/exp2_sph_vs_deform/exp2_paired_comparison.csv) read-only. Interpolation across 6–18 mm gives **2.5419% mean absolute percentage error**. The [original verdict](data/exp2_sph_vs_deform/exp2_verdict_summary.json) records 1.94% separately. The [replay guide](REPRODUCIBILITY.md) explains both timing baselines, source records and the distinction between calibrated and pre-locked checks.

Offline replay uses archived observations. New simulations require solver installations and prepared inputs. OpenCourant and its converter are external AGPL-3.0 dependencies. DEFORM-3D requires a separate license. Solver executables and commercial solver databases are excluded.

# Evidence and replay

The [replication repository](https://github.com/xavierlee8514/hot-forging-replication) reproduces the [paper](paper/main.pdf) figures and control decisions from archived observations. Follow the [root commands](README.md#local-replay) with Python 3.12. The tests, script audit, synthetic example and figure generation run without a solver. To rebuild the manuscript after generating figures, run the following from `paper/` with LaTeX and BibTeX installed.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

## Figure checks

Run `python -B scripts/reproduce_all_figures.py` from the repository root. The [generator](scripts/reproduce_all_figures.py) writes eight PDF, SVG and 600 dpi PNG sets to [paper/figures/](paper/figures/). Each PDF must report `overlaps []` and `clipped []`. PyMuPDF scales text sizes to the manuscript width using the A4 page, 0.88-inch margins and the figure width fraction (0.96 for Figure 1 and 0.98 for the rest). The minimum is 8.0 pt for Figures 1–6 and 8.2 pt for Figures 7–8.

### [1. Screening and verification](paper/figures/fig1_architecture.pdf)

Candidate geometry and press ratings drive the two screens. The completed DEFORM-3D reference enters the comparison branch. The Linux solver route is a proposed extension.

### [2. Valve geometry and completed S3 reference](paper/figures/fig2_baseline_part_and_deform.pdf)

The [industrial baseline](baseline/README.md) contains 13 STEP models, five MP4s, five PNGs and two JSON readbacks. The figure reads three files.

- [Nominal Stage II snapshot](data/exp3b_v3_s2_to_s3/POS_S2_GOOD.npz) supplies the 30,771 SPH particles at a 5.914 mm die gap. Panel (a) projects X–Y in ascending Z order. Panel (b) projects X–Z and highlights particles with |X| < 28 mm and Y < −54 mm. The 289.1 mm span and 32.36 mm boss height annotate the S3 reference geometry separately from the particle coordinates.
- [FIN80 geometry](baseline/data/fin80_l0_geometry_readback.json) supplies the X limits and sealed cavity volumes. Panel (c) divides each axial slab volume by `V_net_hot_mm3`. The five individually rounded shares sum to 100.1%. The central slab spans −45 to +45 mm and contains 42.1% of the cavity.
- [S3 trajectory](baseline/data/s3_deform_trajectory_readback.json) supplies the 62 saved states in closing order for panel (d). The gap decreases from 53.1159496 to 1.459522 mm. The recorded axial series ends at the lower-die peak of 1,548.16 tf, with 1,546.33 tf on the upper die and 147.54 kJ absorbed. The minimum workpiece temperature starts at 900.206 °C, reaches 780.804 °C at 2.38461 mm and ends at 786.568 °C. The maximum starts at 1,150 °C and ends at 1,189.879 °C. The separate `supplementary_readbacks` identify the [boss height source](data/exp2b_remesh_failure/exp2b_summary.json), warm-entry mesh, die order and 99.42% Boolean fill.

The industrial Ø90 × 215 mm cut weighs 10.74 kg. The first three station films preserve earlier runs. The S3 film covers the calibrated warm-entry stroke, starting with 52,293 tetrahedra. The [full-process film](baseline/animations/full_4stage_1A_1B_S2_S3.mp4) joins all four stations.

### [3. DEFORM timing and serial limit](paper/figures/fig3_exp1_deform_ipc.pdf)

The [Part 2 benchmark](data/exp1_deform_ipc/c9i_exp1_part2_results.json) starts with 53,635 tetrahedra. Subtract FEM and remeshing time from wall time to recover overhead. B0 and B6 timed out. Compare the completed B3 and B4 trials for the 4-to-8-rank saving. The [full-stroke timing record](data/exp1_deform_ipc/stroke.json) gives 451 s of FEM and 749 s across 24 remeshes. Treating remeshing as serial gives a fraction of 749 / 1,200 and a limiting speedup of 1.60×.

### [4. SPH load and scaling](paper/figures/fig4_exp2_sph_vs_deform.pdf)

Differentiate the upper rigid-body impulse in the [SPH history](data/exp2_sph_vs_deform/PART_S3T01.csv) over each time interval. Divide the absolute force by 9,806.65 N per metric tonne-force (tf). Use [stroke displacement](data/exp2_sph_vs_deform/stroke.csv) and the [terminal gap datum](data/exp2_sph_vs_deform/PART_S3_TET4_meta.json) to reconstruct decreasing gaps at interval midpoints. Interpolate SPH force at 18, 16, 14, 12, 10, 8 and 6 mm.

Interpolating the 62 saved S3 states reproduces all eight reference loads to 0.01 tf, including the 5.1 mm point outside the seven-pair interval. The [verdict extract](data/exp2_sph_vs_deform/exp2_verdict_summary.json) supplies the DEFORM loads, historical error, timings, memory peaks and endpoint. For each pair, subtract DEFORM from SPH and divide the absolute residual by DEFORM. Averaging those percentages gives **2.5419% MAPE**. The script opens [the paired CSV](data/exp2_sph_vs_deform/exp2_paired_comparison.csv) read-only and compares its header, shape and all five columns against this reconstruction. The historical 1.94% uses an unspecified sampling grid. The peak at 1.4595 mm lies outside the paired interval.

Panel (b) compares [JSON engine elapsed times](data/exp2_sph_vs_deform/strong_scaling_results.json) (5.84× at eight threads) and [verdict timings](data/exp2_sph_vs_deform/benchmark.json) (6.01×). The separate JSON wall-time ratio is 5.99×.

### [5. Tetrahedral remeshing failure](paper/figures/fig5_exp2b_remesh_failure.pdf)

The [segment summary](data/exp2b_remesh_failure/exp2b_summary.json) contains ten remeshes and a failed SEG11 restart. Circles indicate five normal terminations and crosses five interrupted segments. SEG10 reaches 5.5411 mm and 990.32 tf. Corrected volume drift rebounds from −2.89% to −2.44% and ends at −3.04%.

### [6. Conditional campaign timing and oval ablation](paper/figures/fig6_exp3_pipeline_and_oval_ablation.pdf)

Experiment 3 inherited DEFORM motion and recorded 13.79% load MAPE. Its [ledger](data/exp3_pipeline_and_v2_oval/e2e_ledger.json) supplies measured component times for a conditional finishing-stage projection. For N candidates and k promotions, the model uses one optimized sign-off and the measured handoff.

~~~text
k = min(N, max(3, round(0.3 N))) for N ≤ 20, otherwise 8
minutes = 97.3 + (0.45 + 747.651 k + 2.0805 N / 10) / 60
plotted speedup = 115 N / minutes
~~~

At N = 1 the same 109.77-minute workflow gives 1.05× against the 115-minute baseline and 0.89× against the already optimized 97.3-minute run. At N = 10, 20 and 100 the curve gives 8.54×, 13.36× and 58.27×. Panel (b) pairs minimum gap and boss volume for four [un-preformed oval cases](data/exp3_pipeline_and_v2_oval/exp3b_v2_scrap_matrix.json) from Exp. 3B v2. All four were rejected.

### [7. Stage I preforming, S1 → S2](paper/figures/fig7_stage1_preform_s1_to_s2.pdf)

Experiment 3C starts from an analytical Ø85 × 250 mm bar (1,418.6 cm³). The [closure matrix](data/exp3c_s1_to_s2/exp3c_s1_to_s2_closure_matrix.json) stores each case's regional measurements. Divide the material volume in each region by its CAD cavity volume and compare with the [70% threshold](data/exp3c_s1_to_s2/fill.json). The preforming reserve threshold is 25% of 160 kJ, or 40 kJ. Three runs reach the 6 mm evaluation gap. The overweight run ends at 6.64 mm with 31.73 kJ remaining. Its separate particle frame is at 8.27 mm. The **Conditional Pass** denotes 4/4 separation after calibration on these four controls.

### [8. Stage II finishing, S2 → S3](paper/figures/fig8_stage2_finish_s2_to_s3.pdf)

Experiment 3B v3 starts independently from the S2 CAD pocket. Subtract billet Z momentum from total Z momentum, then divide by the effective flywheel mass 2E/v₀² using the [press data](data/exp3c_s1_to_s2/press.json). Integrate velocity by the trapezoidal rule through minimum gap. Differentiate momentum for load and compute the remaining kinetic energy. The 6 mm evaluation line and load and energy bands show part of the decision. The [pre-locked limits](data/exp3b_v3_s2_to_s3/exp3b_v3_frozen_gates.json) also cover boss volume, roof clearance, lateral thrust and minimum gap. Applying every inclusive bound to the [closure matrix](data/exp3b_v3_s2_to_s3/exp3b_v3_closure_matrix.json) reproduces **4/4 designed labels**.

## Die surfaces and thresholds

The [die surfaces](geometry/) retain the original coordinate frame in millimetres. NPZ files store vertices and zero-based triangle indices. The corresponding STL files carry the same surfaces at single precision. The STEP solids in [the baseline](baseline/cad_step/) describe the tooling. Offline replay uses recorded regional measurements.

The 1,600 tf press has a 160 kJ energy rating and a 550 mm/s initial speed. Stage I uses [load ratios](data/exp3c_s1_to_s2/gate_cfg.json) of 0.14 to 0.36, equivalent to 224 to 576 tf. The stem, positive-X arm and negative-X arm have reference volumes of 201.61, 168.21 and 168.26 cm³. Stage II uses the inclusive limits of 400 to 700 tf, at least 50 cm³ in the boss and at least 65 kJ in reserve. The respective maxima for roof clearance, 95th-percentile lateral thrust and minimum die gap are 16 mm, 22 tf and 6.5 mm.

## Data provenance and solver scope

The [review register](data/audit_provenance.json) identifies source verdicts and review decisions. CSVs retain solver headers. Absolute paths are redacted and nonfinite JSON fields are stored as null. Each NPZ contains coordinates in mm, solver density, frame name, starting gap and reconstructed frame gap. [Replay tests](tests/test_replay.py) check array dimensions, positive density, frame gaps, archived labels and paired errors.

For fresh snapshot extraction, [extract.py](scripts/extract.py) expects the original sibling experiment tree, solver decks, ANIM files and the converter executable specified by `ANIM_TO_VTK`. It selects billet part 3 and the contiguous particle nodes before the two master nodes. Run `python -B scripts/extract.py` only when rebuilding the NPZs from those inputs. The archived arrays suffice for all eight figures.

The [preflight tool](src/rd_preflight_gate.py) audits the supplied script for prohibited inputs. The optional `--suite-dir` mode pairs `*_0000.rad` decks with `*_0000.out` Starter logs and requires first-order SPH, rigid bodies, constraints, initial velocity, Type 7 contact and explicit Starter completion with zero errors. It rejects imposed displacement, penetration warning 343, incompatible kinematics and Engine-only logs. Archived receipts describe the original runs. The [upstream scanner](src/upstream/rd_preflight_gate.py) preserves the earlier implementation.

The [screening code](src/l1_sph_scrap_screener.py) returns `INVALID_NUMERICAL_RUN` for missing or nonfinite required measurements and invalid press ratings. The [synthetic example](data/synthetic_demo/demo.py) uses `compute_region_cad_volumes` and supplies all conservation inputs explicitly. Fresh simulations require prepared die meshes and solver installations. The optional material-card diagnostic also requires the plant-side import helper.

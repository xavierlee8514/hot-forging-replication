# Reproducing the figures and screening results

The unit of replay is one recorded experiment. CSV time histories retain solver headers. Absolute machine paths were redacted and nonfinite JSON numbers converted to null. Stage-specific matrices define case order. Source verdict extracts carry the original file name. Experimental controls and the synthetic demonstration have separate directories.

## Figures

1. Architecture is a design diagram. The Linux route represents future work. The comparison stream stays outside candidate generation.
2. Use Part 2 wall time minus FEM and remeshing for residual overhead. B0 and B6 reached a timeout. Compare B3 with B4 on completed runs. The full-stroke serial fraction uses remeshing divided by FEM plus remeshing. Relative throughput multiplies the existing FEM throughput.
3. Figure 3 differentiates upper rigid-body impulse at interval midpoints, divides by 9806.65 N/tf and reconstructs the decreasing gap from stroke.csv. Interpolate the SPH load at 18, 16, 14, 12, 10, 8 and 6 mm. The seven DEFORM loads in exp2_verdict_summary.json come from the gold column of stage2_sph_report.json. The signed residual equals SPH minus DEFORM. Average 100 times its absolute value divided by DEFORM to obtain 2.5419%. The verdict reports 1.94% with unspecified sampling density. The terminal peak at 1.4595 mm is separate. The scaling JSON and verdict cover different timing records.
4. Figure 4 uses SEG01 through SEG10. Circles mark five normal terminations and crosses mark five interrupted segments. SEG10 reaches 5.5411 mm and 990.32 tf. SEG11 is a failed restart. The ten corrected volume errors include a rebound from -2.89% to -2.44% and end at -3.04%.
5. The campaign estimates scale the measured geometry time per ten cases. For up to twenty candidates promote the smaller of N and max(3, round(0.3 N)). Above twenty use eight. Add measured SPH time per promotion, one optimized sign-off and the handoff time. The ledger reports 10, 20 and 100. Other points are projections. The stage 2 load check failed with 13.79% MAPE. The inherited DEFORM trajectory makes this a timing study. The oval series uses minimum gap and local boss volume. All four labels indicate rejection.
6. Integrate vertical velocity by the trapezoid rule through minimum gap. Velocity uses total Z momentum less billet Z momentum divided by flywheel mass 2E/v^2. Differentiate momentum for load. Plot the last 25 mm, with the 6 mm evaluation line and marginal load and energy bands. The full decision includes regional and conservation checks. The matrix stores nominal and fault labels.
7. Figure 7 applies the V4.3.0 preform gate of 25% of 160 kJ. Three cases reach 6 mm. The overweight case ends at 6.64 mm with 31.73 kJ remaining. Its particle projection comes from the separately selected animation frame.

## Stage thresholds

The press settings are 1,600 tf, 160 kJ and 550 mm/s. The target gap is 6 mm. Time-history interpolation and particle-frame sampling use separate records. For the overweight preform the final gap is 6.64 mm and the plotted frame is at 8.27 mm.

- Preforming uses [load ratios](data/exp3c_s1_to_s2/gate_cfg.json) of 0.14–0.36, equivalent to 224–576 tf. Each of the three regions must reach 70% fill. The reference volumes are 201.61, 168.21 and 168.26 cm³ for the negative-Y stem, positive-X arm and negative-X arm. The minimum energy reserve is 40 kJ.
- Finishing uses 400–700 tf, at least 50 cm³ of boss volume and at least 65 kJ of remaining energy. The upper limits are 16 mm for roof clearance, 22 tf for the 95th percentile of plateau force and 6.5 mm for minimum gap. The limits are inclusive.

## Snapshot replay

Each case NPZ stores xyz (mm), density in solver units, frame, start and gap (mm). The lower panels sort by Z and project onto XY. Die NPZ files store vertices (mm) and zero-based triangular faces. STL copies use the same frame at single precision. The meshes are simulation surfaces derived from CAD. Regional measurements are recorded inputs.

## Scope of the gate

The CLI adds a script-only scope and recognizes the exact forbidden-suffix declaration. A regression test checks a subsequent prohibited input. Supply --suite-dir with paired *_0000.rad and *_0000.out files. Every case requires first-order SPH, rigid bodies, constraints, initial velocity, Type 7 contact and a completed Starter summary or normal termination. Any positive error total or error ID blocks the suite. The archived receipts describe their original runs. Static checks cover the configured patterns. The solver traces and reported regional volumes support offline replay. Independent regeneration of customer cavity denominators needs the original dies. The optional material-card diagnostic reference branch uses the local native import helper.

Stripped trial paths and normalized nulls preserve numerical columns. The raw time histories support independent reconstruction. The source report annotations are distinct from recomputed quantities. Reference loads use metric tonne-force (tf).


## File conventions

- exp1 stroke values are FEM seconds, remeshing seconds and count from the full-stroke verdict.
- exp2 benchmark values are memory in MB, reported mean absolute percentage error, peak reference load in tf, travel to failure in mm and terminal failure gap in mm. The engine_s list follows the published thread order. The supplementary Tet4 history sits under tet4.
- exp2b failure contains the reported terminal overprediction in percent. The final segment contains a failed restart. The raw nonfinite fields are null in the distributed summary.
- exp3 campaign contains the optimized and baseline minutes per full run. The ledger preserves the actual promotion counts.
- exp3c press and gate_cfg are literal dictionaries extracted from the evaluation driver. The region threshold comes from the same file.
- The optional native diagnostic branch requires the plant-side helper. The public regression suite uses the offline branch.

## Numerical checks

Run `python -B scripts/reproduce_all_figures.py` to regenerate the seven PDF, SVG and PNG sets and [seven paired loads](data/exp2_sph_vs_deform/exp2_paired_comparison.csv). The replay yields **2.5419% MAPE** over 6-18 mm. The [experiment verdict](data/exp2_sph_vs_deform/exp2_verdict_summary.json) records the separate 1.94% figure, three run times, memory peaks and the DEFORM endpoint. PyMuPDF checks PDF text bounds, overlaps and a minimum effective size of 7.5 pt at the manuscript width.

The [frozen finish limits](data/exp3b_v3_s2_to_s3/exp3b_v3_frozen_gates.json) reproduce all four historical labels from the closure matrix.

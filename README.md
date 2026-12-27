# Hot forging of an asymmetric valve body

![Finish forging with four particle projections](paper/figures/fig6_exp3b_v3_s2_to_s3.png)

[Preforming](paper/figures/fig7_exp3c_s1_to_s2.png) · [Upper preforming die](geometry/S2_UP_clean.stl) · [Lower preforming die](geometry/S2_LO_clean.stl) · [Upper finishing die](geometry/UPPER_clean.stl) · [Lower finishing die](geometry/LOWER_clean.stl)

[Reproduction details](REPRODUCIBILITY.md)

The offline replay uses archived solver traces and eight particle snapshots to reproduce the load comparison and the screening decisions for preforming and finishing. It runs without a DEFORM license. A new commercial reference simulation requires a separately licensed solver and the original project.

## Run from a clean checkout

Use CPython 3.12 (tested on 3.12.2). On Windows replace .venv/bin/python with .venv/Scripts/python.exe. Only dependency installation needs network access.

~~~sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B scripts/replay.py
~~~

The runner regenerates figures and paired loads before running the tests. It stops on the first failing command. Repeated runs replace generated files. Use a writable checkout.

## Expected outputs

| Question | Records under data/ | Expected result |
|---|---|---|
| Where does scaling stall? | exp1_deform_ipc | Fig. 2 separates remeshing and FEM time |
| How closely do the loads agree? | exp2_sph_vs_deform | Fig. 3, seven pairs, 2.5419% MAPE |
| What failed during restart? | exp2b_remesh_failure | Fig. 4, ten segments plus failed restart |
| Which costs were projected? | exp3_pipeline_and_v2_oval | Fig. 5, measured inputs and campaign estimates |
| Can the recorded decisions be recovered? | exp3b_v3_s2_to_s3 and exp3c_s1_to_s2 | Figs. 6–7, one pass and three rejects per stage |

[Figure 1](paper/figures/fig1_architecture.pdf) describes the workflow. [All figures](paper/figures) are available in PDF, SVG and PNG. The seven [paired loads](data/exp2_sph_vs_deform/exp2_paired_comparison.csv) use 18 to 6 mm in 2 mm steps. The mean of the seven absolute percentage errors is 2.5419%.

## Geometry and units

The [four die meshes](geometry) are supplied in NPZ and STL. Each case snapshot contains XYZ coordinates in mm, density in solver units, the frame ID and the initial and sampled gaps in mm. Figures 6 and 7 use XY projections colored by Z.

# Industrial valve-body baseline

Start with the [four-station film](animations/full_4stage_1A_1B_S2_S3.mp4) or the [top view of the finished stroke](deform_renders/s3_cold_top_isometric.png). Two opposed arms feed into a heavy junction with a blind branch toward −Y. The dies close along Z. All CAD dimensions are in millimetres.

| Cold geometry after finishing | Temperature field at the last saved step |
| --- | --- |
| ![Cold valve body seen from above](deform_renders/s3_cold_top_isometric.png) | ![Hot workpiece at the end of S3](deform_renders/s3_hot_temperature_field.png) |

## Part and tooling

The [cold forging blank](cad_step/forging_cold_blank.step) includes draft and machining stock. Compare it with the [finished part](cad_step/forging_finished_part.step) to see which surfaces are machined.

| Station | STEP models | Individual film |
| --- | --- | --- |
| 1A · upsetting | [Upper](cad_step/die_1A_upset_upper.step) · [Lower](cad_step/die_1A_upset_lower.step) | [Upset](animations/stage1A_upsetting.mp4) |
| 1B · V-bending | [Upper](cad_step/die_1B_bend_upper.step) · [Lower](cad_step/die_1B_bend_lower.step) · [−Z stop](cad_step/die_1B_bend_side_negZ.step) · [+Z stop](cad_step/die_1B_bend_side_posZ.step) | [Bend](animations/stage1B_bending.mp4) |
| S2 · preforming | [Upper](cad_step/die_S2_preform_upper.step) · [Lower](cad_step/die_S2_preform_lower.step) | [Preform](animations/stage2_preforming.mp4) |
| S3 · finishing | [Upper](cad_step/die_S3_finish_upper.step) · [Lower](cad_step/die_S3_finish_lower.step) · [Assembly](cad_step/die_S3_finish_assembly.step) | [Single blow](animations/stage3_finishing_1600T.mp4) |

The first three clips show archived station runs. The S3 clip follows the calibrated warm-entry DEFORM-3D run through job 005, step 12. The combined film joins the four views. Industrial stock is Ø90 × 215 mm. Stage I screening starts independently with an analytical Ø85 × 250 mm bar.

## S3 inspection and measurements

Compare [die placement](deform_renders/s3_die_placement.png), [upper](deform_renders/s3_cold_top_isometric.png) and [lower](deform_renders/s3_cold_bottom_isometric.png) cold views, the [hot temperature field](deform_renders/s3_hot_temperature_field.png) and the [defect map](deform_renders/s3_defect_inspection.png).

* [FIN80 geometry](data/fin80_l0_geometry_readback.json) records sealed half-cavities, the flash system, round stock and five axial slabs. The central 90 mm accounts for 42.1% of the hot net cavity. The zone volumes are integrated from the native solids.
* [S3 trajectory](data/s3_deform_trajectory_readback.json) maps 62 saved states to 295 video frames at 30 fps. The last die gap is 1.459522 mm. The axial series ends at the lower-die peak of 1,548.16 tf. The terminal upper-die load is 1,546.33 tf. Temperatures are workpiece extrema at each state. The minimum falls to 780.804 °C and ends at 786.568 °C.

The trajectory omits the render job invocation ID. Its separately labelled `supplementary_readbacks` records warm-entry mesh and temperature settings, terminal fill, die order and the [Exp. 2B boss reference](../data/exp2b_remesh_failure/exp2b_summary.json). Figure 2 projects the [nominal SPH snapshot](../data/exp3b_v3_s2_to_s3/POS_S2_GOOD.npz) at a 5.914 mm gap and labels S3 reference dimensions separately. See the [replay guide](../REPRODUCIBILITY.md).

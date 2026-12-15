# Current calculation order

The manuscript checksum is recorded in [MANUSCRIPT_MAP.json](MANUSCRIPT_MAP.json).
The full entrypoint list and module search paths are in
[CALCULATIONS.json](CALCULATIONS.json). Paths below are relative to [source](source/).

| Section | Current stages |
|---|---|
| 2.3-2.4 | `ch02/static_standard`: templates, specialization, solve and verification. `ch02/level9_joint_square`: exact joint model, SDPB and original-coordinate audit. `ch02/level10plus`: common symbolic-radius map, point models, solve and original primal/dual audits. |
| 2.5 | `ch02/thermal_eeb`: exact tensors/kinematics, EEB assembly and fitted-radius scan. `ch02/thermal_reference/plot_reference.py` is the latest comparison plot. `ch02/thermal_level10` keeps the full-769-source conditional export/reconstruction kernels; reported energy intervals are Level 7/8. |
| 3.1-3.2 | `ch03/realtime_fit/L6` and `L8` are the completed fitted-radius sources. Their parent contains shared repairs and the exact deployed symbolic audit driver. `tools/materialize_realtime.py` verifies the packaged numeric/symbolic inputs. `plot_current_bounds.py` reads the retained accepted endpoints. |
| 3.2 and B | `ch03/gaussian`: native ensembles, aggregation and enlarged-N extrapolation. Use `plot_current_comparison.py` for the current bootstrap comparison. |
| 3.3 and C | `ch03/J_level8`: exact closure, sparse geometry, common-kernel/face reduction, native SDPB workers and original source audit. `plot_radius_J_level68.py` combines Level-6/8 data and `ch03/gaussian_quench` results. |
| 4.1-4.2 | In `ch04/support`: `export_finiteN_fixed_source_20261122.wls`, `reduce_n8_fixed_rows_20261120.py`, `compile_n8_fixed_pencil_20261120.py`, `solve_n8_fixed_faststop_20261122.py`, then `audit_n8_fixed_original_lift_20261120.py`. The rank/point are recorded in the source inputs; the N8 filenames identify the shared fixed-source implementation. |
| 4.3, retained Level 8+ | `ch04/full_color_rotation` and the `su3_*` workers in `ch04/support` provide representation/Gram construction, modular/exact reconstruction, face reduction, K bounds and original-cone audits for the retained 146-block calculation. |
| 4.3, Level 10 | `ch04/fusion_level10` supplies fusion, contacts and raw Gram/Ward packets. Follow `ch04/su3_level10_finite_norm/README.md` for the tail kernel, finite Ward selection, exact finite-form coordinates, physical K min/max models and audits. The unfiltered formal quotient is an intermediate, not the final finite-norm SDP. |
| 5 | `ch05/generalN/calculate_bounds.py` supplies sum-rule inputs. `three_moment/optimize_and_verify.py`, `inverse_square/verify.py` and `joint/combined.py` implement the stages plotted by `joint/compare_stages.py`. The first two stages remain because the final method and figure use them. |
| A | The retained ground-state notebook builds the complex-time MQM benchmark. `appendix_A/frequency` implements Matsubara/spectral bounds, Fourier reconstruction and the independent SOS comparison. The old thermal-time pilot and digitized comparison are removed. |

Current records are under [results](results/); deployed small inputs are under
[inputs](inputs/). Large generated packets, exact inverses, solver outputs and
runtime configuration are described in [INPUTS.md](INPUTS.md).

## Independent response replays

```sh
python source/ch05/three_moment/replay_certificates.py
python source/ch05/inverse_square/replay.py
python source/ch05/joint/replay.py
```

Set `BFSS_RESULTS_ROOT` to a copy of `results` to keep replay outputs separate
from frozen records. The collection check replayed 16, 12 and 32 directions,
respectively. Set `BFSS_FIGURE_OUTPUT` to choose a separate output directory
for the current Python figure entrypoints.

## Finite-N update, 2026-12-16

Section 4 now uses the [complete SU(3) workflow](source/ch04/COMPLETE_SU3.md).
The m=1 and 5338-variable entries above describe historical input stages;
the current model has 348 real PSD blocks and 488/489 free variables.
Current K and R4 data/plots are under `results/ch04/su3_complete/` and
`source/ch04/figures/`. They are numerical candidates with individual audit
flags, not a uniform collection of strict dual-bound certificates.

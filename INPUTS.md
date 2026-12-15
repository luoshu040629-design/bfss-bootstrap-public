# Inputs and runtime configuration

The internal source closure is recorded in [DEPENDENCIES.json](DEPENDENCIES.json).
Large generated symbolic tables are identified by hash in [GENERATED_INPUTS.json](GENERATED_INPUTS.json).
Third-party packages and compiled solvers are listed in [THIRD_PARTY.md](THIRD_PARTY.md).

| Calculation | Included inputs | Generated/runtime prerequisites |
|---|---|---|
| Static Levels 6-10+ | Current figure CSV/JSON records and exact templates | Generated moment/Gram caches, maps and SDPB inputs. The affine exact template, cached Q-Ward tables and optional `finite-n-level6-prepared-sdp.wl` are generated model inputs, not source libraries. |
| Frozen large-N context | Common/worker/BFSS sources in `source/common/largeN_frozen` | GroupMath and matching immutable source catalogs. `BFSS_FROZEN_COMMON` selects the frozen common file; source-fingerprint checks remain active. |
| Thermal EEB | Completed scan, fit, MC and reference-line data | Exact GroupMath tensors and invariant-polynomial tables. Each special-polynomial directory's `metadata.wl` is generated tensor metadata, used with the exact basis-alignment records. |
| Thermal Level 10 | Full-769-source export and current exact reconstruction kernels | Sealed high-moment rows, modular triangles, coefficient maps and matching runtime gates. This preparation is separate from the completed Level-7/8 energy results. |
| Fitted-radius real time | Both endpoint grids, audits, compressed numeric tables, original symbolic source, dynamic tensors, pilot and manifests | `tools/materialize_realtime.py` copies the matching code, unpacks 31 tables and verifies numeric/symbolic manifests in an empty directory. Remaining preparation uses NumPy/SciPy; solving uses MOSEK; symbolic replay uses Mathematica. Set `BFSS_AUDIT_MODEL` to the materialized model directory for the audit driver. |
| Gaussian and quench | Current extrapolated curves, alignment metadata and combined radius/J inputs | Raw per-trajectory arrays for a new fit and native exact source pencils for a new bootstrap solve. Current plot scripts use the compact inputs directly. |
| Finite N=3/8 | Current curve data and fixed-source reduction/audit code | Original WXF source, exact equality/Gram packets and the full reduced pencil. Configure `BFSS_SOURCE_WXF`, `BFSS_FIXED_OUT`, `BFSS_TARGET`, and `BFSS_N` for export. |
| SU(3), 146 blocks | Representation action coefficients, pinned public algebra, curve data and audits | Projection records, exact Ward/Gram pencils and solution files. The `support/su3_full_20261121` shim resolves to the single `full_color_rotation` implementation. |
| SU(3), finite-norm Level 10 | Fusion/contact sources, all retained tail maps, rank/coordinate records and dated Gram checks | Rationalized representation closure, original Gram packets, inverse-column chunks and matching native checkpoints. Configure the documented R/D/H/F/S/U roots. Current physical workers enforce 348 blocks and 5338 variables without tau or trace caps. |
| Current response | Exact outer moment boxes, finite-support seeds and three-stage certificates | Independent replays need SymPy/mpmath; no cluster or external certificate data are needed. |
| Quartic ground state | Self-contained ground-state notebook and surface renderer | The notebook generates `mqm_ground_complex_level6_d2_grid25_mosek_values.csv`. Select that CSV with `BFSS_MQM_GROUND_CSV` and output with `BFSS_MQM_OUTPUT`. The removed thermal-time notebook is not needed. |
| Quartic frequency | Current Matsubara/spectral/reconstruction modules and result tables | CVXPY and a suitable SDP solver for a new optimization. Use the scripts' `--help` options to choose folders and cutoff. |

SLURM workers retain their explicit rank, environment and data-root contracts.
No automatic submission/monitoring service, license file, password, SSH key,
solver binary or native checkpoint is included. Large generated model files
are prerequisites for a new full solve; source-closure checks do not replace
the numerical or algebraic audits of that solve.

## Complete SU(3) finite-N release, 2026-12-16

The current workflow is `source/ch04/COMPLETE_SU3.md`. Compact model sizes,
candidate curves and same-vector endpoint evidence are included in
`results/ch04/su3_complete/`. Replotting needs no cluster data. Mathematical
regressions require python-flint and the existing scientific requirements.

Full regeneration additionally needs the finite-norm Gram/source archives,
the admitted 61906-row catalog and exact affine/chart packets, coordinate
maps, solver input manifests, MPI/SDPB, and storage appropriate to those
large generated inputs. These are external generated data, not bundled
binary SDP/checkpoint files. Configure `WARD_DATA_ROOT`, `WARD_OUTPUT_ROOT`,
`BFSS_SU3_WORKSPACE`, stage JSON files and worker-specific paths before HPC
execution. Keep source/input SHA checks and use matching solver versions.
The archived December 8 5338-variable model is an input stage, not the current
488-variable fixed-radius result. No runtime credentials are distributed.

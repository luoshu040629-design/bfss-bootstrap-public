# Complete finite-N SU(3) calculation (2026-12-16)

This is the current Section 4 workflow. The `m=1` construction is a method
reference; plotted curves use full color-rotation component spaces. The
December 8, 5338-variable model is an intermediate input, not the current SDP.

| Quantity | Level 6 | Level 7 | Level 9 | Level 10 |
|---|---:|---:|---:|---:|
| Coordinates before physical equality reduction | 53 | 146 | 1833 | 6650 |
| Independent physical equality rank | 39 | 124 | 1672 | 6162 |
| Fixed-radius free real coordinates | 14 | 22 | 161 | 488 |
| Real PSD blocks | 53 | 74 | 202 | 348 |

Level 10 has 6654 ambient coordinates, two invisible coordinate gauges, and
independently fixed normalization/radius. The enlarged catalog has 61906
admitted real rows, including 20946 real rows from 10473 complex top sources.
The augmented rank is 6294; after joint auxiliary projection, physical rank
is 6162. Free radius gives 489 variables. Real block orders sum to 9559;
the maximum order is 188.

## Finite norms and admissible identities

The finite-norm tail kernels remain in use. Under the assumed factorized
`2+1` cluster radial density `r^-10 dr`, a row growing as `r^e` requires
`e < 9/2`. At one-sided integer cutoff `d=2*nX+4*nP+3*nF <= 10`, only the
pure `X^5` rows reach the dangerous leading growth. Eighteen rank-one leading
maps are removed as row combinations, not by zeroing divergent moments.
Finite scalar expectation forms are formed before imposing identities.
Cluster expansion and Ward operator domains remain explicit assumptions.

The grade-19 source contents are `(8,0,1)`, `(6,1,1)`, `(4,2,1)`, `(2,3,1)`,
`(1,2,3)`, `(3,1,3)`, `(5,0,3)`, `(0,1,5)`, and `(2,0,5)`. The catalog keeps
admitted supersymmetry Ward, Gauss, rotation, Hamiltonian, and stationarity
families, including canonical contacts. The 196 excluded legacy equations
are not restored. Complete decomposition covers the selected representation
spaces; it is not an enumeration theorem for all domain-valid identities.

For `A q + B z + b = 0`, physical consequences use `Y B = 0`. No auxiliary
moment is set to zero. Modular pivots accelerate the solve; characteristic-zero
reconstruction and replay certify the resulting row span. Lower levels select
whole admissible equations at their own moment cutoff and eliminate them
independently, without inheriting the Level-10 quotient or deleting terms.

## Code and execution order

Keep `fusion_level10` workers together so local imports resolve. Original and
published hashes are in [source-release-20261216.json](fusion_level10/source-release-20261216.json).

| Stage | Files in `fusion_level10/` |
|---|---|
| Characters and exact Q brackets | `ward_scope.py`, `generate_high_ward.py`, `high_ward_multiplier_plan.py`, `high_ward_row_action.py`, `high_ward_general_batch.py` |
| Grade-19 projection and dependency reuse | `high_ward_homogeneous_source.py`, `high_ward_probe_lookup.py`, `high_ward_exact_dixon_batch.py`, `high_ward_gauged_exact.py` |
| Joint physical/auxiliary elimination | `high_ward_joint_nuisance.py`, `high_ward_full_modular_joint.py`, `high_ward_raw_joint_prepare.py`, `high_ward_verified_raw_selection.py` |
| All-block export | `high_ward_full_raw_chart_prepare.py`, `high_ward_full_raw_export.py`, `full_raw_scaled_export_worker_v1.py` |
| Lower-level whole-equation selection | `lower_complete_equation_select_worker_v1.py`, `lower_complete_exact_elimination_worker_v1.py`, `lower_complete_affine_gram_worker_v1.py` |
| K and radial SDP workers | `K_interval_native_worker_v1.py`, `full_raw_r4_worker_v1.py`, `full_raw_global_x2_pilot_worker_v1.py` |
| Original-coordinate replay | `full_raw_rechart_audit_math_v1.py`, `full_raw_global_x2_audit_math_v1.py`, `full_raw_global_x2_original_audit_worker_v1.py` |
| Exact common kernels and face checks | `high_ward_exact_direction_psd_v1.py`, `full_raw_certified_face_audit_math_v2.py` |
| Analytic quadratic color-rotation example | `quadratic_channels.py` |

Export and audit workers consume hash-bound generated inputs; they do not
replace their generation. Large Gram packets, inverse columns, native
checkpoints, SDPB binaries and cluster runtimes are not checked into Git.
Set `WARD_DATA_ROOT`, `WARD_OUTPUT_ROOT`, and `BFSS_SU3_WORKSPACE`, and configure
stage JSON files and worker-specific paths before a new HPC deployment.
The source inventory preserves mathematical code and makes the main workspace
override explicit; original deployment defaults are not portable cluster
configuration. Review a worker before launching it. Verification commands
below never allocate nodes or submit solver jobs.

## Observables and numerical data

`R2=sum_I Tr(X_I X_I)`, `x2=<R2>/27`, and `r4=<(R2)^2>/729`. The fourth
moment is an independent double trace, not `<R2>^2`. K and r4 scans leave other
observables free. The normalized native gap target `1e-7` is distinct from
an absolute physical objective gap. Solves use 512-bit arithmetic.

[figure-data.json](../../results/ch04/su3_complete/figure-data.json) includes
76 lower-level fixed-radius K samples, 30 Level-10 K directions, the 71 stored
r4 directions (including hidden Level 7/9 data), and common same-vector
endpoints. Per-point audit flags and source hashes are retained. Current
figures display K Levels 6/7/9/10 and r4 Levels 6/10. Line segments are visual
guides between numerical candidates.

The latest maximum-radius terminal vector gives approximately
`x2=1.388531281339064`, `K=0.884009603552704`, `r4=2.209438875529137`.
Its terminal native gap is `5.3742672716e-9`; all 348 original primal Gram
blocks and original dual PSD checks pass. This is a feasible candidate for
the admitted SDP, not a certified maximum-radius upper bound: exact original
dual stationarity is false. Its residual contracted with large coordinates
affects the physical objective gap. Numerical PSD checks and small native
gaps must not be relabeled as strict dual certificates.

## Lightweight verification and figures

Install `requirements-scientific.txt`, including `python-flint`, for exact
arithmetic. From the repository root:

```sh
python source/ch04/verify_complete.py
python source/ch04/fusion_level10/quadratic_channels.py
python source/ch04/figures/make_figure.py --output outputs/finite-n
python verify_archive.py
```

The figure script uses repository-relative compact data and writes PNG, SVG
and PDF without HPC storage. Titles keep their original ordinary weight;
larger dark axes/legends are spaced to avoid overlap. This immediately
reproducible figure workflow is separate from generating large solver inputs.

## Figure previews

![SU(3) kinetic candidates](../../results/ch04/su3_complete/SU3-K-complete.png)

![SU(3) normalized fourth-moment candidates](../../results/ch04/su3_complete/SU3-R2-R4-complete.png)

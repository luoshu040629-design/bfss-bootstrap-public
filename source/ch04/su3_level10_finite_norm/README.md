# SU(3) Level 10: December 8 finite-norm input stage

> Historical intermediate stage. The current 488/489-variable, 348-block
> complete model and enlarged Ward catalog are documented in
> [COMPLETE_SU3.md](../COMPLETE_SU3.md). Counts below describe the dated
> input stage, not the latest SDP or figures.

This is the finite-norm revision of the retained SU(3) Level-10 Gram problem,
copied from the calculation sources on 2026-12-08. Start here for this
calculation rather than the earlier 146-block construction in
[`../support`](../support/). The SU(N) representation construction is general;
the tail maps and dimensions in this directory are specifically for SU(3).

## Removing divergent directions

With the assumed factorized SU(3) two-cluster radial density proportional to
`r^(-10) dr`, an operator row growing as `r^e` has finite norm only if
`2e - 10 < -1`. At the present cutoff `d = 2 n_X + 4 n_P + 3 n_fermion <= 10`,
the dangerous rows are the pure five-X rows. Their leading value is evaluated
on `X^I = r n^I diag(1, 1, -2)` and its color/rotation orbit.

For a normalized leading functional `t` with pivot `t_p = 1`, retain
`O_j - t_j O_p` for `j != p`. This preserves finite linear combinations
instead of deleting every five-X row. There are 18 affected sectors. The
rank-one upper bound follows from the multiplicity-free color orbit and
symmetric spatial harmonics; the exact orbit evaluations check the implemented
maps. The algebraic checks and the physical tail/domain assumptions are recorded
separately in the accompanying results.

The scalar forms are combined before taking expectations. In the stored
normalization, a degree-ten form is replaced by

```text
F_fin = F - F(H n) / 7776 * (Tr sum_I X^I X^I)^5,
H = diag(1, 1, -2).
```

The cancelled, individually divergent reference moment is not assigned a
physical expectation value. Ward relations must consequently be selected again
in the finite-form domain; applying the previous full Ward quotient would
introduce three additional restrictions.

| Quantity | Finite-norm system |
|---|---:|
| Gram rows before / after the tail kernel | 4963 / 4945 |
| Pure five-X rows before / after | 718 / 700 |
| Previously proved Ward null directions retained in the kernel | 116 |
| Hermitian multiplicity rows after those nulls | 4829 |
| Nonempty PSD blocks | 348 |
| Largest Hermitian / real block order | 94 / 188 |
| Sum of real block orders | 9559 |
| Finite-outer real Ward rows / exact rank | 13014 / 1312 |
| Formal real moment coordinates | 6654 |
| Rank of retained finite forms / invisible gauges | 6652 / 2 |
| Physical variables at fixed normalization and x2 | 5338 |

The final count is `6652 - 1312 - 2 = 5338`, where the final two conditions
fix normalization and `Tr sum X^2 = 27 x2`. The two invisible gauges have
already been removed in the finite-form rank 6652.

## Calculation order

Keep the files in [`workers`](workers/) together so that local imports resolve.
The source bytes and their original filenames are listed in
[`source-provenance.json`](source-provenance.json).

| Stage | Calculation entrypoints |
|---|---|
| Leading tail and row-kernel checks | [`tail/tail_kernel.py`](tail/tail_kernel.py), [`tail/validate_tail_maps.py`](tail/validate_tail_maps.py) |
| Finite scalar and cone preparation | [`exact_finite_coordinates.py`](workers/exact_finite_coordinates.py), [`fixed_kernel_projection.py`](workers/fixed_kernel_projection.py), [`prepare_numeric_export.py`](workers/prepare_numeric_export.py) |
| Admit finite Ward rows and determine the rank gap | [`finite_ward_admission.py`](workers/finite_ward_admission.py), [`audit_finite_ward_admission_rank.py`](workers/audit_finite_ward_admission_rank.py), [`audit_finite_ward_exact_gaps.py`](workers/audit_finite_ward_exact_gaps.py) |
| Restore directions lost in the earlier Ward quotient | [`build_physical_fixed_ward_gap.py`](workers/build_physical_fixed_ward_gap.py), [`build_safe_sdp_chart_v2.py`](workers/build_safe_sdp_chart_v2.py) |
| Extract original finite Gram and Ward forms | [`extract_finite_forms_v2.py`](workers/extract_finite_forms_v2.py) |
| Select independent forms over a prime | [`prepare_modular_forms_v2.py`](workers/prepare_modular_forms_v2.py), [`select_finite_form_basis_v2.py`](workers/select_finite_form_basis_v2.py), [`modular_form_pivots.cpp`](workers/modular_form_pivots.cpp) |
| Exact rational column solves after the sqrt(2) gauge | [`invert_finite_form_basis.py`](workers/invert_finite_form_basis.py), [`invert_finite_form_columns_mt.py`](workers/invert_finite_form_columns_mt.py) |
| Reexpress every retained form and export reusable pencils | [`export_finite_forms_process_parallel.py`](workers/export_finite_forms_process_parallel.py), [`validate_finite_form_transform.py`](workers/validate_finite_form_transform.py) |
| Specialize x2 and build uncapped K objectives | [`kmm7_point_specializer_v1.py`](workers/kmm7_point_specializer_v1.py), [`prepare_kmm7_models_v1.py`](workers/prepare_kmm7_models_v1.py), [`assemble_kmm7_point_v1.py`](workers/assemble_kmm7_point_v1.py) |
| Check conversion and MPI block layouts | [`validate_kmm7_converter_v1.py`](workers/validate_kmm7_converter_v1.py), [`run_kmm7_layout_core8_v1.py`](workers/run_kmm7_layout_core8_v1.py), [`validate_kmm7_layout_core8_v1.py`](workers/validate_kmm7_layout_core8_v1.py); corresponding core16 files are also included |
| SDPB and binary-checkpoint continuation | [`run_kmm7_worker_core16_guarded_v5.py`](workers/run_kmm7_worker_core16_guarded_v5.py), [`run_kmm7_binary_continuation_worker_v4.py`](workers/run_kmm7_binary_continuation_worker_v4.py) |
| Original-pencil Gram replay and min/max transition | [`audit_kmm7_latest_grams_20261208_v1.py`](workers/audit_kmm7_latest_grams_20261208_v1.py), [`kmm7_maximum_contract_v1.py`](workers/kmm7_maximum_contract_v1.py) |

`exact_finite_coordinates.py` and `prepare_numeric_export.py` also produce
the earlier 5336-variable coordinates/configuration used as intermediate
inputs. The finite-Ward rebuild and finite-form export supersede that quotient.
The final physical model is required to have `Variables=5338`, `Blocks=348`,
`TauRemoved=True`, `TraceCapRemoved=True`, and `PhysicalKOneBasedIndex=1`.
The minimum and maximum use precisely the same physical coefficients and
opposite signs for the K objective. Tau and trace caps appear only in the
intermediate strictness diagnostics.

The exact column solves verify the required coordinate right inverse. This is
the identity used by the exported finite forms; the stored records distinguish
it from verification of an entire square inverse. Different x2 values share
the same finite-form basis and variable pencil; only the constants are
specialized. The seven-point preparation script contains the original batch
list, which can be changed for a new batch after its inputs are configured.

## Inputs and execution

The solver workers run on Linux with Python, python-flint, MPI, SDPB, and a
C++11 compiler with zlib. Match the SDPB build when reading its native binary
checkpoints. The archived binary decoder is for the recorded 512-bit layout.
Windows can run the lightweight verification below with standard Python.

Large generated Gram packets, exact inverse columns, solver installations,
native checkpoints, and license files are not included. The source records
their hashes and configured locations. Configure the original `R`, `D`, `H`,
`F`, `S`, `U` data roots in the workers and the `R` root in the tail programs
before a new deployment. Keep the source hash checks when relocating inputs.
Place `tail-evaluation-closure.json.gz` and its projection/representation inputs
at the paths expected by `tail_kernel.py`; it generates
`exact-tail-kernel-maps.json`. The stored retained maps can be checked without
these large files.

The scripts preserve the original SLURM rank/environment contracts. Individual
workers are calculation steps rather than an automatic submission service.
Running `prepare_kmm7_models_v1.py` prepares inputs; solver workers are launched
only within an explicitly configured allocation. See the relevant worker for
`SLURM_*`, `KMM7_*`, `FINITE_*`, and `SEVEN_POINT_ROOT` variables.

From the repository root, run:

```sh
python source/ch04/su3_level10_finite_norm/verify_release.py
python verify_archive.py
```

The first command checks source hashes and local dependencies, all 18 exact
tail-kernel maps, the stored dimension/rank identities, objective reversal,
and checkpoint decoding contracts. It does not run a solver or submit a job.
The frozen algebraic records and the dated Gram replay are under
[`results/ch04/su3_level10_finite_norm`](../../../results/ch04/su3_level10_finite_norm/).
Their dates and scope are retained: positive checkpoint Gram matrices alone
are not a certified K bound, and these records do not establish the physical
tail/domain assumptions.

# SU(3) Level-10 finite-norm records

These compact records accompany the [calculation sources](../../../source/ch04/su3_level10_finite_norm/).

| Record | Scope |
|---|---|
| [retained-row-maps.json](retained-row-maps.json) | All 18 exact leading-tail kernels over Q(sqrt(2)) |
| [tail-kernel-review-compact.json](tail-kernel-review-compact.json) and its [.gz archive](tail-kernel-review-compact.json.gz) | Original compact source checks, normalized leading functionals, orbit evaluations, and hashes |
| [tail-kernel-validation.json](tail-kernel-validation.json) | Source replay, finite row counts, and inclusion of the 116 proved Ward null directions |
| [grade-screen.json](grade-screen.json) | Grade-by-grade row screening |
| [ward-finite-form-screen.json](ward-finite-form-screen.json) | Initial Ward-domain screening; the subsequent finite-Ward rebuild is recorded in the build summary |
| [finite-form-build-summary.json](finite-form-build-summary.json) | Frozen coordinate-basis, exact right-inverse, finite-Ward rank, and coefficient-export records; 5338 variables and 348 blocks |
| [gram-audit-snapshot-20261208.json](gram-audit-snapshot-20261208.json) | Dated checkpoint Gram replay; each point retains its generation, iteration, and source/result hashes |
| [semantic-input-hashes.json](semantic-input-hashes.json) | Semantic input references |

Earlier checks retain their original scope flags. In particular, the first
tail-kernel validation predates the finite-Ward rank proof; the later build
summary supplies the corresponding rank and coordinate records. The archived
Gram replay checks do not by themselves establish an optimal or certified K
bound. Large solver and inverse files remain external generated inputs.

Run the [offline verifier](../../../source/ch04/su3_level10_finite_norm/verify_release.py)
to check the copied source hashes, exact retained maps, stored dimension
identities, objective contract, and checkpoint decoder.

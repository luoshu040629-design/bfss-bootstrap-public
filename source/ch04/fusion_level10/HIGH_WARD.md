# Admitted grade-19 Ward catalog and complete Level-10 reduction

See [the current finite-N workflow](../COMPLETE_SU3.md) for entrypoints,
dimensions, input configuration and numerical status.

The polynomial grade is `d=2*nX+4*nP+3*nF`. A Level-10 Gram product has grade
at most 20, while one-sided rows have grade at most 10. Q graded brackets
have source cutoff 19; source grade is not the PSD level. Product-generator
coverage alone does not cover these brackets.

`full_color_rotation.pairing.graded_commutator` and `full_color_rotation.ward`
retain one- and three-contact quantum terms. Their regressions distinguish
the exact Moyal-Clifford bracket from a first-order variation. Local Q actions
on cached rows of grade <=10 can use the proven first-order shortcut; the
subsequent Gram products still retain all canonical contacts.

Production reuses covariant rows, fusion paths and coefficient oracles.
Grade-19 generation includes all nine field-content sectors and their lower
contacts. Dependency-aware projections, a common modular pivot solve and
batched exact Dixon/gauge solves avoid building large target polynomials or
repeating the old elimination for every RHS. Every admitted final row is
replayed in characteristic zero. Modular rank alone is not an exact replay.

The completed catalog contains 61906 admitted real rows, including 20946
top-source rows. Joint physical/auxiliary rank is 6294; physical rank after
auxiliary and null-direction elimination is 6162. There are 488 free real
coordinates at fixed radius, and 489 with free radius. The 348 real PSD blocks
have total order 9559 and maximum order 188.

Finite expectation forms and operator-domain admission precede elimination.
The 196 excluded legacy rows are not reintroduced. Auxiliary projection
computes left-kernel consequences of the joint system and never sets unknown
auxiliaries to zero. Finite-norm assumptions remain necessary after exact
algebraic replay. Catalog coverage is not an exhaustive-domain theorem.
Lower Levels 6/7/9 select whole equations at their own cutoffs and reduce
independently; displayed curves use complete component decomposition.

`source-release-20261216.json` records original/published worker hashes.
The main workspace is configurable by `BFSS_SU3_WORKSPACE`; data roots and
stage manifests must also be configured. Solvers, large tensors and native
checkpoints remain external inputs. Live-monitoring RPC launch payloads are
not part of this release.

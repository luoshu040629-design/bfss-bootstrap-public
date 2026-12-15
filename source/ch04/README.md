# Finite-N calculations

The current SU(3) calculation is documented in [COMPLETE_SU3.md](COMPLETE_SU3.md):
full color-rotation decomposition, finite-norm rows, the admitted grade-19
catalog, exact joint auxiliary elimination, and K/R4 numerical candidates.

| Calculation | Current code |
|---|---|
| Representation library and exact brackets | [full_color_rotation](full_color_rotation/) |
| Ward generation, projection and exact reduction | [fusion_level10/HIGH_WARD.md](fusion_level10/HIGH_WARD.md) |
| Complete Levels 6/7/9 | Whole-equation selectors and lower-level workers in [fusion_level10](fusion_level10/) |
| Current Level 10 | 348 real PSD blocks, 488 fixed-radius / 489 free-radius variables; [workflow](COMPLETE_SU3.md) |
| Original Gram/dual checks | Original-audit workers and exact math in [fusion_level10](fusion_level10/) |
| Current K and fourth-moment figures | [figures/make_figure.py](figures/make_figure.py) |
| Analytic quadratic SU(3) example | [quadratic_channels.py](fusion_level10/quadratic_channels.py) |

The [m=1 support](support/) and [December 8 finite-norm stage](su3_level10_finite_norm/)
are historical method/input dependencies. Their old numerical scans and
5338-variable count do not describe the current complete model or figures.
Large generated inputs and external solvers are listed in [INPUTS.md](../../INPUTS.md).
The verification and figure entrypoints do not submit cluster jobs.

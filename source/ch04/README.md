# Finite-N calculations

| Calculation | Code |
|---|---|
| N=3/8 m=1 Level 8+ | [support](support/): fixed-source export, rank reduction, exact kernels, SDPB and lift audits |
| Retained SU(3) Level 8+, 146 blocks | [representation library](full_color_rotation/) and `su3_*` workers in [support](support/) |
| SU(3) Level-10 fusion/contacts | [fusion_level10](fusion_level10/) |
| SU(3) finite-norm Level 10 | [su3_level10_finite_norm](su3_level10_finite_norm/): 348 physical blocks, 5338 variables |
| Current manuscript figure | [figures/make_figure.py](figures/make_figure.py) |

The `support/su3_full_20261121` shim routes existing imports to the single
retained representation implementation. Raw Gram/Ward preparation precedes
the finite-norm rebuild; the earlier unfiltered SDP is not the physical
348-block model. Model/data configuration is described in [INPUTS.md](../../INPUTS.md).

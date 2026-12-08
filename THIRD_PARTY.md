# External software and retained public algebra

* Distributed and high-precision workers target Linux/POSIX with SLURM.
  The retained `reduction.py` uses Python's POSIX `resource` module.
  Container entrypoints additionally need Singularity/Apptainer and the
  matching SDPB image; direct entrypoints use the documented solver paths.
* Wolfram Mathematica and GroupMath for symbolic generators and replay.
* MOSEK for the corresponding conic solves; SDPB/SDPA-GMP and MPI for their
  high-precision workflows. Solver binaries and licenses are installed separately.
* Python 3.10+ for collection verification. Scientific programs additionally use
  NumPy, SciPy, SymPy, mpmath, Matplotlib, python-flint, gmpy2, CVXPY, Clarabel
  and psutil where listed in `DEPENDENCIES.json`. MOSEK's Python module is
  needed by its solver entrypoints.
* C++11 and zlib for the retained compiled sparse exporters/assemblers.
* The public [SU2-BFSS](https://github.com/asmichel/SU2-BFSS) source is pinned at
  commit `96b19b1fef98486e43bc2527604966c86afd7ca7`. The representation
  algebra and `sdp.py` interface required by the retained workers are included under its
  `vendor/bfss` directory with the upstream [license](source/ch04/full_color_rotation/vendor/LICENSE).
  All retained imports of this package resolve inside the repository.

The recorded SDPB native-checkpoint decoder is for the matching 512-bit binary
layout. Match the solver build before using native binary files. None of the
lightweight source-verification commands installs packages or starts jobs.

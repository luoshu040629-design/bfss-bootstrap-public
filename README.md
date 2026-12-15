# BFSS bootstrap: current manuscript calculations

Code and compact inputs for the manuscript. **Finite-N sources updated on 2026-12-16**; other calculation snapshots retain their stated dates.
[MANUSCRIPT_MAP.json](MANUSCRIPT_MAP.json) records its checksum and file
associations. [CALCULATIONS.json](CALCULATIONS.json) lists the current
entrypoints and Python paths for each calculation.

| Manuscript | Current code |
|---|---|
| 2.3-2.4 | [Static Levels 6-8+](source/ch02/static_standard/), [complete Level 9](source/ch02/level9_joint_square/), [parametric Level 10+](source/ch02/level10plus/) |
| 2.5 | [Completed thermal EEB scan](source/ch02/thermal_eeb/), [latest energy comparison](source/ch02/thermal_reference/), [Level-10 full-source preparation](source/ch02/thermal_level10/) |
| 3.1-3.2 | [Completed Level-6/8 real-time calculation](source/ch03/realtime_fit/) at `x2 = 3705721611463/9000000000000` |
| 3.2 and B | [Gaussian evolution and current comparison](source/ch03/gaussian/) |
| 3.3, B and C | [Equal-time radius/J](source/ch03/J_level8/) and [Gaussian quench](source/ch03/gaussian_quench/) |
| 4 and C.4 | [Complete SU(3) finite-N workflow](source/ch04/COMPLETE_SU3.md): 61906 admitted real rows, 348 real PSD blocks, 488 fixed-radius / 489 free-radius variables |
| 4: figures and analytic example | [K and normalized R4 figures](source/ch04/figures/make_figure.py), [quadratic SU(3) channels](source/ch04/fusion_level10/quadratic_channels.py) |
| 5 | [General-N sum rules](source/ch05/generalN/) and [joint response bounds](source/ch05/joint/), with the three stages shown in the current figure |
| A and C | [Quartic ground-state benchmark](source/appendix_A/notebooks/) and [frequency/reconstruction code](source/appendix_A/frequency/) |

See [CHAPTER_MAP.md](CHAPTER_MAP.md) for the calculation order and
[INPUTS.md](INPUTS.md) for included inputs, generated model files and runtime
configuration. Figure scripts write to a separate output folder.

```sh
python verify_archive.py
python tools/verify_dependencies.py
python source/ch04/verify_complete.py
```

These checks cover hashes, syntax, internal source dependencies, entrypoints
and the compact finite-norm algebra. Independent response-certificate replays
are described in the chapter map. They do not submit cluster jobs.
Software requirements are in [THIRD_PARTY.md](THIRD_PARTY.md).

The unchanged deployed real-time sources and numeric/symbolic inputs can be
unpacked and checked in an empty directory:

```sh
python tools/materialize_realtime.py --destination /path/to/empty/run-directory
```

This public repository contains the current calculation sources, compact
inputs, results used by the manuscript figures, and their internal dependencies.
[CURATION_REPORT.json](CURATION_REPORT.json) describes the retained scope.
Large generated model data and separately installed solvers are listed in
[INPUTS.md](INPUTS.md) and [THIRD_PARTY.md](THIRD_PARTY.md).

Install the Python scientific packages with:

```sh
python -m pip install -r requirements-scientific.txt
```

The required public SU2-BFSS algebra and SDP interface are included at their
documented upstream revision, with its license; no separate `bfss` installation
is required for these retained workers.

Public repository: [luoshu040629-design/bfss-bootstrap-public](https://github.com/luoshu040629-design/bfss-bootstrap-public), branch `main`.

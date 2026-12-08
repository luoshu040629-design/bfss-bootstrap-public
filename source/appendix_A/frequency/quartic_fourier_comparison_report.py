"""Compare controlled Matsubara reconstruction against independent time SOS."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from quartic_mqm_fourier_reconstruction import contact_tail


def read_complete(path):
    data = json.loads(path.read_text())
    if not data.get("complete"):
        raise ValueError(f"Incomplete run: {path}")
    return data


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def report(root, level):
    runs = {n: read_complete(root / f"fourier-level{level}-N{n}" / "reconstruction.json") for n in (2, 4, 8)}
    times = {d: read_complete(root / f"time-sos-level{level}-d{d}" / "time-sos.json") for d in (6, 8)}
    output = root / f"fourier-comparison-level{level}"
    output.mkdir(parents=True, exist_ok=True)
    seed = runs[8]["metadata"]["moment_intervals"]
    for run in list(runs.values()) + list(times.values()):
        assert run["metadata"]["moment_intervals"] == seed
        assert run["metadata"]["beta"] == runs[8]["metadata"]["beta"]
        assert run["metadata"]["g"] == runs[8]["metadata"]["g"]
    for n, run in runs.items():
        assert all(row[side].get("numerically_validated") for row in run["frequency_bounds"] + run["time_bounds"]
                   for side in ("lower", "upper"))
        witness = run["joint_relaxation_witness"]
        assert witness.get("numerically_validated")
        for row in run["frequency_bounds"]:
            value = witness["XX_coefficients"][row["n"]]
            assert row["lower"]["value"] - 2e-7 <= value <= row["upper"]["value"] + 2e-7
    for run in times.values():
        assert all(row[side].get("numerically_validated") for row in run["bounds"] for side in ("lower", "upper"))

    reference = {}
    for tau in (row["tau"] for row in times[6]["bounds"]):
        candidates = [next(row for row in run["bounds"] if row["tau"] == tau) for run in times.values()]
        reference[tau] = {"lower": max(row["lower"]["value"] for row in candidates),
                          "upper": min(row["upper"]["value"] for row in candidates)}
    comparison, convergence = [], []
    for n, run in runs.items():
        differences = []
        for row in run["time_bounds"]:
            tau = row["tau"]
            if tau not in reference:
                continue
            ref = reference[tau]
            lower, upper = (row[side]["value"] for side in ("lower", "upper"))
            overlap = min(upper, ref["upper"]) - max(lower, ref["lower"])
            assert overlap >= -2e-6
            differences.extend([abs(lower-ref["lower"]), abs(upper-ref["upper"])])
            comparison.append({"cutoff":n, "tau":tau, "fourier_lower":lower, "fourier_upper":upper,
                "time_sos_lower":ref["lower"], "time_sos_upper":ref["upper"],
                "lower_endpoint_difference":lower-ref["lower"], "upper_endpoint_difference":upper-ref["upper"],
                "overlap_width":overlap, "fourier_band_width":upper-lower,
                "uniform_remainder_bound":run["metadata"]["uniform_contact_corrected_remainder_bound"]})
        convergence.append({"cutoff":n, "maximum_endpoint_difference_to_time_sos":max(differences),
            "uniform_contact_corrected_remainder_bound":run["metadata"]["uniform_contact_corrected_remainder_bound"],
            "midpoint_band_width":next(row for row in comparison if row["cutoff"]==n and row["tau"]==.5)["fourier_band_width"]})
    write_csv(output / "comparison.csv", comparison)
    write_csv(output / "convergence.csv", convergence)

    finest = runs[8]
    beta = finest["metadata"]["beta"]
    tau = np.linspace(0, beta, 401)
    coefficient_bounds = np.array([[row[side]["value"] for row in finest["frequency_bounds"]]
                                   for side in ("lower", "upper")])
    weights = np.column_stack([np.ones(len(tau)), 2*np.cos(2*np.pi*tau[:, None]/beta*np.arange(1, 9))])
    correction = contact_tail(beta, 8, tau)
    error = finest["metadata"]["uniform_contact_corrected_remainder_bound"]
    lower = np.sum(np.where(weights >= 0, weights*coefficient_bounds[0], weights*coefficient_bounds[1]), axis=1) + correction-error
    upper = np.sum(np.where(weights >= 0, weights*coefficient_bounds[1], weights*coefficient_bounds[0]), axis=1) + correction+error
    lower[[0,-1]], upper[[0,-1]] = finest["x2"]["lower"]["value"], finest["x2"]["upper"]["value"]
    common = np.array(finest["joint_relaxation_witness"]["XX_coefficients"])
    curves = {}
    for n in (2, 4, 8):
        raw = common[0] + 2*np.cos(2*np.pi*tau[:, None]/beta*np.arange(1,n+1)) @ common[1:n+1]
        curves[f"raw_N{n}"] = raw
        curves[f"contact_corrected_N{n}"] = raw + contact_tail(beta, n, tau)
    corrected = curves["contact_corrected_N8"]
    assert np.max(abs(corrected-corrected[::-1])) < 1e-12
    assert np.max(lower-corrected) <= error+2e-6 and np.max(corrected-upper) <= error+2e-6
    curve_rows = [{"tau":float(t), "component_outer_lower":float(lower[k]), "component_outer_upper":float(upper[k]),
                   **{name:float(values[k]) for name,values in curves.items()}} for k,t in enumerate(tau)]
    write_csv(output / "reconstructed-curves.csv", curve_rows)

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.3), constrained_layout=True)
    axes[0].fill_between(tau, lower, upper, color="#487dba", alpha=.23, label=r"$N_f=8$ component outer envelope")
    for label, source, color, marker in (("Fourier joint bounds", finest["time_bounds"], "#153f72", "o"),
                                         ("Independent time SOS", reference, "#bd3f43", "s")):
        if isinstance(source, dict):
            points = [(t, r["lower"], r["upper"]) for t,r in source.items()]
        else:
            points = [(r["tau"], r["lower"]["value"], r["upper"]["value"]) for r in source if r["tau"]>0]
        x, lo, hi = np.array(points).T
        style = (dict(marker=marker, s=100, facecolors="none", edgecolors=color, linewidths=1.5, zorder=5)
                 if marker == "o" else dict(marker=marker, s=24, color=color, zorder=6))
        axes[0].scatter(x, lo, label=label, **style)
        axes[0].scatter(x, hi, **style)
        axes[0].scatter(beta-x, lo, **style)
        axes[0].scatter(beta-x, hi, **style)
    axes[0].set(xlabel=r"$\tau$", ylabel=r"$\langle\mathrm{tr}\,X(\tau)X(0)\rangle_\beta$", xlim=(0,beta))
    axes[0].legend(fontsize=8, frameon=False)
    n = np.arange(1,9)
    lo, hi = coefficient_bounds[:,1:]
    midpoint = (lo+hi)/2
    axes[1].errorbar(n, midpoint, yerr=np.vstack([midpoint-lo,hi-midpoint]), fmt="o", ms=4,
                     capsize=3, color="#265891", label=r"Direct $F_{X,X,n}$ interval")
    axes[1].plot(n, beta/(2*np.pi*n)**2, "--", color="#63715e", label=r"$1/(\beta\nu_n^2)$ contact term")
    axes[1].set(xlabel="Matsubara mode n", ylabel=r"$F_{X,X,n}$", yscale="log", xticks=n)
    axes[1].legend(fontsize=9, frameon=False)
    fig.suptitle(f"Planar quartic matrix QM, beta=g=1, operator level {level}", fontsize=12)
    for ax in axes:
        ax.grid(alpha=.18)
    for extension in ("png","pdf"):
        fig.savefig(output / f"reconstruction.{extension}", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.1), constrained_layout=True)
    cutoffs = [r["cutoff"] for r in convergence]
    axes[0].loglog(cutoffs, [r["maximum_endpoint_difference_to_time_sos"] for r in convergence], "o-",
                   color="#bd3f43", label="Largest bound-endpoint difference to time SOS")
    axes[0].loglog(cutoffs, [r["uniform_contact_corrected_remainder_bound"] for r in convergence], "s--",
                   color="#265891", label="Uniform inverse-Fourier remainder bound")
    axes[0].set(xlabel="Positive frequency cutoff N", ylabel="Absolute difference / error", xticks=cutoffs)
    axes[0].legend(fontsize=8, frameon=False)
    for n,color in ((2,"#ba7738"),(4,"#438265")):
        axes[1].plot(tau, curves[f"contact_corrected_N{n}"]-corrected, color=color,
                     label=f"Corrected N={n} minus N=8, same joint example")
    axes[1].axhline(0, color="#666666", lw=.7)
    axes[1].set(xlabel=r"$\tau$", ylabel="Change in reconstructed example", xlim=(0,beta))
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0,0))
    axes[1].legend(fontsize=8, frameon=False)
    for ax in axes:
        ax.grid(alpha=.18)
    for extension in ("png","pdf"):
        fig.savefig(output / f"convergence.{extension}", dpi=180)
    plt.close(fig)

    summary = {"level":level, "beta":beta, "g":finest["metadata"]["g"], "convergence":convergence,
        "all_numerically_validated":True, "time_and_frequency_intervals_overlap":True,
        "maximum_same_example_change_N2_to_N8":float(np.max(abs(curves['contact_corrected_N2']-corrected))),
        "maximum_same_example_change_N4_to_N8":float(np.max(abs(curves['contact_corrected_N4']-corrected))),
        "frequency_witness_factorization_gaps":finest["joint_relaxation_witness"]["lifted_factorization_gaps"],
        "legacy_time_results_valid_comparison":False,
        "legacy_reason":"invalid adjacent matrix-word reduction and external digitized x2 interval",
        "infinite_hierarchy_convergence_proved":False, "unique_physical_correlator_determined":False,
        "rigorously_certified":False}
    (output / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("D:/CodexRuns/quartic-matsubara"))
    parser.add_argument("--level", type=int, default=6)
    args = parser.parse_args()
    report(args.root, args.level)

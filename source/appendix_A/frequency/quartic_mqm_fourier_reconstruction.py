"""Direct Matsubara XX bounds and controlled inverse-Fourier reconstruction."""

import argparse
import csv
import json
from pathlib import Path
import time

import cvxpy as cp
import numpy as np
from scipy.special import zeta

from quartic_mqm_matsubara import Bootstrap
from quartic_mqm_spectral_moments import (
    add_frequency_enclosures, intervals_from_run, spectral_targets,
)


def add_tail_enclosures(model, families):
    count = 0
    for family in families.values():
        seed = np.array(family["vectors"][0], dtype=float).reshape(-1)
        tail = seed @ model.tail @ seed
        partial = 0.
        for j, k in enumerate(range(1, max(family["targets"]) + 1, 2)):
            exponent = 2 * j + 2
            omitted_sum = (model.beta / (2 * np.pi)) ** exponent * zeta(exponent, model.max_mode + 1)
            partial += 4 / model.beta * (-1) ** j * omitted_sum * model.affine(family["targets"][k])
            slack = (partial - tail) * (-1) ** j
            model.cones.append(cp.reshape(slack, (1, 1), order="C") >> 0)
            count += 1
    model.constraints = model.equalities + model.cones
    model.problem = cp.Problem(model.problem.objective, model.constraints)
    return count


def contact_tail(beta, cutoff, tau):
    x = np.asarray(tau) / beta
    bernoulli = x * x - x + 1 / 6
    n = np.arange(1, cutoff + 1)
    return beta / 2 * bernoulli - 2 * np.sum(
        np.cos(2 * np.pi * np.expand_dims(x, -1) * n) * beta / (2 * np.pi * n) ** 2, axis=-1)


def remainder_bound(beta, cutoff, s3_upper):
    return 4 * s3_upper / beta * (beta / (2 * np.pi)) ** 4 * zeta(4, cutoff + 1)


def run(args):
    start = time.perf_counter()
    intervals, seed_path = intervals_from_run(args.seed_run, args.beta, args.g, 2e-5)
    model = Bootstrap(args.level, args.cutoff // 2, args.beta, args.g, moment_intervals=intervals)
    families = {name: spectral_targets(model, (0,) * len(name)) for name in ("X", "XX", "XXX")}
    frequency_count = add_frequency_enclosures(model, families)
    tail_count = add_tail_enclosures(model, families)
    index = model.ambient.index((0,))
    s3_upper = .5 + 4 * args.g * intervals["mu_XX"][1]
    error = float(remainder_bound(args.beta, args.cutoff, s3_upper))
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    payload = {"metadata": {
        "model": "planar ungauged quartic matrix QM", "beta": args.beta, "g": args.g,
        "level": args.level, "cutoff": args.cutoff, "source_size": len(model.active), "ambient_size": model.n,
        "moment_intervals": intervals, "seed_run": seed_path,
        "frequency_convention": "F_n=beta^-1 integral exp(-i nu_n tau) C(tau) dtau",
        "frequency_stieltjes_constraints": frequency_count, "tail_stieltjes_constraints": tail_count,
        "uniform_contact_corrected_remainder_bound": error,
        "factorization": "square PSD/chord and McCormick outer envelopes",
        "EEB_used": False, "rigorously_certified": False,
        "assembly_seconds": time.perf_counter() - start}, "frequency_bounds": [], "time_bounds": []}

    def checkpoint():
        (output / "reconstruction.json").write_text(json.dumps(payload, indent=2))

    print(json.dumps(payload["metadata"]), flush=True)
    for n in range(args.cutoff + 1):
        scale = 1. if n == 0 else (2 * np.pi * n / args.beta) ** 2
        weights = np.zeros(args.cutoff + 1)
        weights[n] = scale
        row = {"n": n, "nu": 2 * np.pi * n / args.beta}
        for side, sign in (("lower", 1), ("upper", -1)):
            result = model.solve(("fourier-sum", weights, index, index), sign, args.solver)
            if "value" in result:
                result["scaled_objective_value"] = result["value"]
                result["value"] /= scale
            row[side] = result
        payload["frequency_bounds"].append(row)
        print(json.dumps({"frequency": row}), flush=True)
        checkpoint()
    payload["x2"] = {side: model.solve(None, sign, args.solver)
                     for side, sign in (("lower", 1), ("upper", -1))}
    for fraction in args.times:
        tau = fraction * args.beta
        row = {"tau": tau, "tau_over_beta": fraction, "remainder_bound": error}
        if fraction == 0:
            row.update({side: dict(result) for side, result in payload["x2"].items()})
            row["remainder_bound"] = 0.
        else:
            weights = np.r_[1., 2 * np.cos(2 * np.pi * fraction * np.arange(1, args.cutoff + 1))]
            correction = float(contact_tail(args.beta, args.cutoff, tau))
            for side, sign in (("lower", 1), ("upper", -1)):
                result = model.solve(("fourier-sum", weights, index, index), sign, args.solver)
                if "value" in result:
                    result["corrected_partial_sum_bound"] = result["value"] + correction
                    result["value"] += correction - sign * error
                row[side] = result
        payload["time_bounds"].append(row)
        print(json.dumps({"time": row}), flush=True)
        checkpoint()
    if all(r.get("numerically_validated") for r in payload["x2"].values()):
        midpoint = np.mean([r["value"] for r in payload["x2"].values()])
        witness = model.witness(midpoint, args.solver)
        if witness.get("numerically_validated"):
            witness["XX_coefficients"] = [a[index][index] for a in witness["F_real"]]
            witness["continuous_extension_certified"] = False
        payload["joint_relaxation_witness"] = witness
    payload["complete"] = True
    payload["total_seconds"] = time.perf_counter() - start
    checkpoint()
    for kind, key in (("frequency", "frequency_bounds"), ("time", "time_bounds")):
        with (output / f"{kind}-bounds.csv").open("w", newline="") as handle:
            writer = csv.writer(handle)
            coordinate = "n" if kind == "frequency" else "tau"
            writer.writerow([coordinate, "lower", "upper", "lower_status", "upper_status"])
            for row in payload[key]:
                writer.writerow([row[coordinate]] + [row[s].get("value", "unresolved") for s in ("lower", "upper")] +
                                [row[s]["status"] for s in ("lower", "upper")])
    print(json.dumps({"complete": True, "seconds": payload["total_seconds"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[6, 8], default=6)
    parser.add_argument("--cutoff", type=int, default=8)
    parser.add_argument("--beta", type=float, default=1.)
    parser.add_argument("--g", type=float, default=1.)
    parser.add_argument("--times", nargs="+", type=float, default=[0., .125, .25, .375, .5])
    parser.add_argument("--seed-run", default="D:/CodexRuns/quartic-matsubara/matrix-words-level6-order2-all")
    parser.add_argument("--solver", default="MOSEK")
    parser.add_argument("--output", default="D:/CodexRuns/quartic-matsubara/fourier-level6-N8")
    args = parser.parse_args()
    if args.cutoff < 2 or args.cutoff % 2 or args.beta <= 0 or args.g < 0 or any(t < 0 or t > .5 for t in args.times):
        parser.error("Require even cutoff>=2, beta>0, g>=0 and 0<=tau/beta<=1/2")
    run(args)

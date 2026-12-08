"""Bound thermal Wightman spectral moments directly in the Matsubara SDP.

s_k[O] = integral omega^k rho_O(omega) d omega, for Hermitian X^r.
Hamiltonian iterates and static Grams define the moments; no density is fitted.
"""

import argparse
import csv
import json
from pathlib import Path
import time

import cvxpy as cp
import numpy as np
import sympy as sp

from quartic_mqm_matsubara import Bootstrap, label


def reduce_static(model, expression):
    rows = model.static_rows
    pivots = [next(i for i, coefficient in enumerate(row[:-1]) if coefficient) for row in rows]
    free = [i for i in range(len(model.symbols)) if i not in pivots]
    substitutions = {model.symbols[p]: row[-1] - sum(row[f] * model.symbols[f] for f in free)
                     for p, row in zip(pivots, rows)}
    return sp.expand(expression.subs(substitutions))


def spectral_targets(model, word=(0,), maximum=8):
    polynomials = [{word: sp.Integer(1)}]
    for _ in range((maximum + 1) // 2):
        image = {}
        for w, coefficient in polynomials[-1].items():
            for t, c in model.alg.image(w).items():
                image[t] = image.get(t, 0) + coefficient * c
        image = {w: sp.expand(c) for w, c in image.items() if c != 0}
        if any(w not in model.ambient for w in image):
            break
        polynomials.append(image)
    vectors = [sp.Matrix([polynomial.get(w, 0) for w in model.ambient])
               for polynomial in polynomials]
    gram = sp.Matrix.hstack(*vectors).T * model.symbolic_M * sp.Matrix.hstack(*vectors)
    targets = {}
    for k in range(min(maximum, 2 * (len(vectors) - 1)) + 1):
        values = [reduce_static(model, gram[a, k - a]) for a in range(len(vectors))
                  if 0 <= k - a < len(vectors)]
        if any(sp.expand(value - values[0]) != 0 for value in values):
            raise ValueError(f"Stationarity does not identify Gram representations of {label(word)} s_{k}")
        targets[k] = values[0]
    return {"word": word, "polynomials": polynomials, "vectors": vectors, "targets": targets}


def add_frequency_enclosures(model, families):
    count = 0
    for family in families.values():
        seed = np.array(family["vectors"][0], dtype=float).reshape(-1)
        for n in range(1, model.max_mode + 1):
            z = (2 * np.pi * n / model.beta) ** 2
            partial = 0.
            for j, k in enumerate(range(1, max(family["targets"]) + 1, 2)):
                partial += (-1) ** j * model.affine(family["targets"][k]) / z ** j
                scaled_fourier = model.beta * z / 2 * (seed @ model.A[n] @ seed)
                slack = partial - scaled_fourier if j % 2 == 0 else scaled_fourier - partial
                matrix = cp.reshape(slack, (1, 1), order="C")
                model.cones.append(matrix >> 0)
                count += 1
    model.constraints = model.equalities + model.cones
    model.problem = cp.Problem(model.problem.objective, model.constraints)
    return count


def intervals_from_run(folder, beta, g, padding):
    path = Path(folder) / "bounds.json"
    data = json.loads(path.read_text())
    metadata = data["metadata"]
    if metadata["beta"] != beta or metadata["g"] != g:
        raise ValueError("Seed run beta and coupling do not match")
    if "independent matrix words" not in metadata.get("static_algebra", ""):
        raise ValueError("Seed run does not use the audited matrix-word algebra")
    x4 = next(row for row in data["bounds"] if row["n"] == 0 and row["left"] == "1"
              and row["right"] == "XXXX" and row["part"] == "real")
    result = {}
    for name, bounds in (("mu_XX", data["x2"]), ("mu_XXXX", x4)):
        if not all(bounds[side].get("numerically_validated") for side in ("lower", "upper")):
            raise ValueError(f"Seed run has unvalidated {name} bounds")
        result[name] = [bounds["lower"]["value"] - padding, bounds["upper"]["value"] + padding]
    return result, str(path)


def run(args):
    start = time.perf_counter()
    intervals, seed_path = intervals_from_run(args.seed_run, args.beta, args.g, args.padding)
    model = Bootstrap(args.level, args.order, args.beta, args.g, moment_intervals=intervals)
    enclosure_families = {name: spectral_targets(model, tuple(0 for _ in name), args.maximum)
                          for name in ("X", "XX", "XXX")}
    families = {name: enclosure_families[name] for name in args.operators}
    enclosure_count = add_frequency_enclosures(model, enclosure_families) if not args.no_enclosures else 0
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    metadata = {"model": "large-N ungauged quartic one-matrix QM", "level": args.level,
        "beta": args.beta, "g": args.g, "maximum_matsubara_mode": model.max_mode,
        "source_size": len(model.active), "ambient_size": model.n,
        "source_words": [label(w) for w in model.active],
        "ambient_words": [label(w) for w in model.ambient],
        "spectral_convention": "s_k[O]=integral_R omega^k rho_O(omega) d omega; rho_O is positive thermal Wightman measure",
        "detailed_balance": "rho_O(-omega)=exp(-beta*omega)*rho_O(omega)",
        "seed_run": seed_path, "moment_intervals": intervals, "interval_padding": args.padding,
        "factorization": "square PSD/chord and McCormick product outer envelopes",
        "lifted_products": len(model.lifted), "matsubara_stieltjes_enclosures": enclosure_count,
        "operators_optimized": args.operators,
        "enclosure_operators": list(enclosure_families) if not args.no_enclosures else [],
        "density_reconstructed": False, "EEB_used": False, "rigorously_certified": False,
        "assembly_seconds": time.perf_counter() - start,
        "maximum_gram_power": {name: len(family["vectors"]) - 1 for name, family in families.items()}}
    print(json.dumps(metadata), flush=True)
    rows = []
    payload = {"metadata": metadata, "bounds": rows}
    for name, family in families.items():
        for k, expression in family["targets"].items():
            row = {"operator": name, "k": k, "static_expression": str(expression)}
            row.update({side: model.solve(("static", expression), sign, args.solver)
                        for side, sign in (("lower", 1), ("upper", -1))})
            rows.append(row)
            print(json.dumps(row), flush=True)
            (output / "spectral-bounds.json").write_text(json.dumps(payload, indent=2))
    x2 = next((row for row in rows if row["operator"] == "X" and row["k"] == 0), None)
    if x2 and all(x2[s].get("numerically_validated") for s in ("lower", "upper")):
        witness = model.witness((x2["lower"]["value"] + x2["upper"]["value"]) / 2, args.solver)
        if witness.get("numerically_validated"):
            witness["spectral_moments"] = {name: {str(k): float(model.affine(expression).value)
                if isinstance(model.affine(expression), cp.Expression) else float(model.affine(expression))
                for k, expression in family["targets"].items()} for name, family in families.items()}
        payload["joint_relaxation_witness"] = witness
    payload["complete"] = True
    payload["total_seconds"] = time.perf_counter() - start
    (output / "spectral-bounds.json").write_text(json.dumps(payload, indent=2))
    with (output / "spectral-bounds.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["operator", "k", "lower", "upper", "lower_status", "upper_status", "static_expression"])
        for row in rows:
            values = [row[s].get("value", ("-inf" if s == "lower" else "inf")
                if row[s]["status"] == "unbounded" else "unresolved") for s in ("lower", "upper")]
            writer.writerow([row["operator"], row["k"]] + values +
                            [row[s]["status"] for s in ("lower", "upper")] + [row["static_expression"]])
    print(json.dumps({"complete": True, "total_seconds": payload["total_seconds"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[6, 8], default=8)
    parser.add_argument("--order", type=int, default=1)
    parser.add_argument("--beta", type=float, default=1.)
    parser.add_argument("--g", type=float, default=1.)
    parser.add_argument("--maximum", type=int, default=8)
    parser.add_argument("--operators", choices=["X", "XX", "XXX"], nargs="+", default=["X", "XX", "XXX"])
    parser.add_argument("--seed-run", default="D:/CodexRuns/quartic-matsubara/matrix-words-level6-order2-all")
    parser.add_argument("--padding", type=float, default=2e-5)
    parser.add_argument("--no-enclosures", action="store_true")
    parser.add_argument("--solver", default="MOSEK")
    parser.add_argument("--output", default="D:/CodexRuns/quartic-matsubara/spectral-level8-order1")
    args = parser.parse_args()
    if args.order < 1 or args.maximum < 0 or args.padding <= 0 or args.beta <= 0 or args.g < 0:
        parser.error("Invalid order, maximum, padding, beta, or coupling")
    run(args)

"""Export numerical bounds and a jointly feasible relaxation witness.

Cauchy estimates are explicitly marked; failed optimization is not infeasibility.
"""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path


def export(folder):
    folder = Path(folder)
    payload = json.loads((folder / "bounds.json").read_text())
    if "x2" not in payload:
        raise ValueError(f"The run in {folder} is still incomplete")
    metadata, bounds = payload["metadata"], payload["bounds"]
    metadata.setdefault("bounds_are_rigorously_certified", False)
    metadata.setdefault("hamiltonian_density", "tr(P^2/2+X^2/2+g X^4)")
    metadata["hamiltonian"] = "N Tr(P^2/2+X^2/2+g X^4)"
    metadata.setdefault("trace_normalization", "tr=Tr/N, tr(1)=1, [X_ij,P_kl]=i delta_il delta_jk/N")
    witness = payload.get("joint_relaxation_witness", {})
    labels = metadata["ambient_words"]
    diagonal_upper = {(r["n"], r["left"]): r["upper"].get("value")
                      for r in bounds if r["left"] == r["right"] and r["part"] == "real"
                      and (r["upper"].get("numerically_validated") or
                           r["upper"]["status"] in ("exact-symmetry", "linear-equality"))}
    rows = []
    maximum_witness_bound_violation = 0.
    for row in bounds:
        row = json.loads(json.dumps(row))
        i, j = labels.index(row["left"]), labels.index(row["right"])
        estimates = []
        for k in (0, row["n"]) if row["part"] == "real" else (0,):
            a = diagonal_upper.get((k, row["left"]))
            b = diagonal_upper.get((k, row["right"]))
            if a is not None and b is not None and a >= 0 and b >= 0:
                estimates.append(math.sqrt(a * b) + 2e-5)
        for side, sign in (("lower", -1), ("upper", 1)):
            result = row[side]
            if result["status"] == "solver-error":
                if side == "lower" and i == j and row["part"] == "real":
                    row[side] = {"status": "psd-diagonal-bound", "value": 0.,
                                 "original_solver_status": "solver-error"}
                elif estimates:
                    row[side] = {"status": "psd-cauchy-outer", "value": sign * min(estimates),
                                 "original_solver_status": "solver-error"}
        if witness.get("numerically_validated"):
            row["joint_relaxation_example"] = witness[
                "F_real" if row["part"] == "real" else "F_imag"][row["n"]][i][j]
            value = row["joint_relaxation_example"]
            for side, sign in (("lower", 1), ("upper", -1)):
                if "value" in row[side]:
                    maximum_witness_bound_violation = max(maximum_witness_bound_violation,
                        sign * (row[side]["value"] - value))
        rows.append(row)
    payload["bounds_with_psd_fallbacks"] = rows
    payload["maximum_witness_bound_violation"] = maximum_witness_bound_violation
    payload["status_counts"] = dict(Counter(r[s]["status"] for r in bounds for s in ("lower", "upper")))
    payload["active_unresolved_sides"] = [
        {"n": r["n"], "left": r["left"], "right": r["right"], "part": r["part"], "side": s}
        for r in rows for s in ("lower", "upper")
        if r["left"] in metadata["active_words"] and r["right"] in metadata["active_words"]
        and r[s]["status"] in ("solver-error", "unbounded")]
    (folder / "moments.json").write_text(json.dumps(payload, indent=2))
    for filename, selected in (("moments.csv", rows), ("active-moments.csv", [r for r in rows
        if r["left"] in metadata["active_words"] and r["right"] in metadata["active_words"]])):
        with (folder / filename).open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["n", "omega", "left", "right", "part", "lower", "upper",
                             "lower_status", "upper_status", "joint_relaxation_example"])
            for r in selected:
                values = [r[s].get("value", "-inf" if s == "lower" else "inf")
                          if r[s]["status"] != "solver-error" else "unresolved" for s in ("lower", "upper")]
                writer.writerow([r[k] for k in ("n", "omega", "left", "right", "part")] + values +
                                [r[s]["status"] for s in ("lower", "upper")] +
                                [r.get("joint_relaxation_example", "")])
    print(json.dumps({"folder": str(folder), "direct_status_counts": payload["status_counts"],
                      "active_unresolved_sides": len(payload["active_unresolved_sides"]),
                      "witness_validated": witness.get("numerically_validated", False),
                      "maximum_witness_bound_violation": maximum_witness_bound_violation}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", nargs="+")
    for folder in parser.parse_args().folders:
        export(folder)

"""Independent Euclidean matrix-SOS dual with audited matrix-word endpoints.

Polynomial multipliers test M' E + M D = 0 on two intervals in [0,beta/2].
Full KMS reflection is imposed by the symmetric midpoint and reflected kernel.
"""

import argparse
import csv
import json
from pathlib import Path
import time

import cvxpy as cp
import numpy as np
import sympy as sp

from quartic_mqm_matsubara import symbolic_model
from quartic_mqm_spectral_moments import intervals_from_run


def coefficients(matrix, symbols):
    zero = dict.fromkeys(symbols, 0)
    constant = np.array(matrix.subs(zero), dtype=float)
    linear = [np.array(matrix.applyfunc(lambda e: sp.expand(e).coeff(symbol)), dtype=float)
              for symbol in symbols]
    return constant, linear


class TimeSOS:
    def __init__(self, level, degree, beta, g, intervals):
        start = time.perf_counter()
        (_, active, ambient, indices, J, D, M, B, symbols, rows, lifted) = symbolic_model(level, g)
        self.beta, self.degree = beta, degree
        self.n, self.s = len(ambient), len(active)
        self.symbols, self.M = symbols, M
        self.J, self.D = J, D
        self.index = ambient.index((0,))
        self.E = np.eye(self.n)[:, indices]
        parity = np.array([len(w) % 2 for w in ambient])
        self.blocks = [np.flatnonzero(parity == p) for p in (0, 1)]
        positions = [(i, j) for i in range(self.n) for j in range(self.s)
                     if parity[i] == parity[indices[j]]]
        self.selection = np.zeros((self.n * self.s, len(positions)))
        for k, (i, j) in enumerate(positions):
            self.selection[i * self.s + j, k] = 1.
        static_cones = [M, B]
        for powers, lifted_symbol in lifted.items():
            factors = [(s, p) for s, p in zip(symbols, powers) if p]
            if sum(powers) != 2 or any(str(s) not in intervals for s, _ in factors):
                raise ValueError("Missing intervals for static factorization product")
            if len(factors) == 1:
                x = factors[0][0]
                lower, upper = intervals[str(x)]
                static_cones.extend([sp.Matrix([[1, x], [x, lifted_symbol]]),
                                     sp.Matrix([[(lower + upper) * x - lower * upper - lifted_symbol]])])
            else:
                x, y = (factor[0] for factor in factors)
                lx, ux = intervals[str(x)]
                ly, uy = intervals[str(y)]
                static_cones.extend(sp.Matrix([[value]]) for value in (
                    lifted_symbol - lx * y - ly * x + lx * ly,
                    lifted_symbol - ux * y - uy * x + ux * uy,
                    ux * y + ly * x - ux * ly - lifted_symbol,
                    lx * y + uy * x - lx * uy - lifted_symbol))
        for name, (lower, upper) in intervals.items():
            symbol = sp.Symbol(name, real=True)
            if symbol not in symbols:
                raise ValueError(f"Unretained interval variable {name}")
            static_cones.extend([sp.Matrix([[symbol - lower]]), sp.Matrix([[upper - symbol]])])
        self.static_coefficients = [coefficients(matrix, symbols) for matrix in static_cones]
        self.Mconst, self.Mlinear = coefficients(M, symbols)
        self.H = np.array([row[:-1] for row in rows], dtype=float)
        self.b = np.array([row[-1] for row in rows], dtype=float)
        self.assembly_seconds = time.perf_counter() - start

    def interval_sos(self, polynomial, equalities, cones):
        r = self.degree // 2
        for block in self.blocks:
            size = len(block)
            q0 = cp.Variable((size * (r + 1), size * (r + 1)), symmetric=True)
            q1 = cp.Variable((size * r, size * r), symmetric=True)
            cones.extend([q0 >> 0, q1 >> 0])
            for k in range(self.degree + 1):
                coefficient = np.zeros((size, size))
                for i in range(r + 1):
                    j = k - i
                    if 0 <= j <= r:
                        coefficient = coefficient + q0[i*size:(i+1)*size, j*size:(j+1)*size]
                for i in range(r):
                    for shift, sign in ((0, 1), (2, -1)):
                        j = k - shift - i
                        if 0 <= j < r:
                            coefficient = coefficient + sign * q1[i*size:(i+1)*size, j*size:(j+1)*size]
                equalities.append(coefficient == polynomial[k][np.ix_(block, block)])

    def solve(self, tau, sign=1, solver="MOSEK"):
        if not 0 < tau <= self.beta / 2:
            raise ValueError("Time target must lie in (0,beta/2]")
        equalities, cones = [], []

        def multipliers(length):
            P, R = [], []
            for _ in range(self.degree + 1):
                u = cp.reshape(self.selection @ cp.Variable(self.selection.shape[1]), (self.n, self.s), order="C")
                P.append((u @ self.E.T + self.E @ u.T) / 2)
                R.append((u @ self.D.T + self.D @ u.T) / 2)
            polynomial = [R[k] - (2 / length) * (k + 1) * P[k+1] if k < self.degree else R[k]
                          for k in range(self.degree + 1)]
            self.interval_sos(polynomial, equalities, cones)
            return sum((-1) ** k * p for k, p in enumerate(P)), sum(P)

        left_start, left_end = multipliers(tau)
        target = np.zeros((self.n, self.n))
        target[self.index, self.index] = sign
        if tau < self.beta / 2:
            right_start, right_end = multipliers(self.beta / 2 - tau)
            jump = target + left_end - right_start
            midpoint = (right_end + self.J @ right_end @ self.J.T) / 2
            for block in self.blocks:
                cones.extend([jump[np.ix_(block, block)] >> 0, midpoint[np.ix_(block, block)] >> 0])
        else:
            midpoint = target + left_end
            midpoint = (midpoint + self.J @ midpoint @ self.J.T) / 2
            cones.extend(midpoint[np.ix_(block, block)] >> 0 for block in self.blocks)

        duals = [cp.Variable(constant.shape, symmetric=True) for constant, _ in self.static_coefficients]
        cones.extend(z >> 0 for z in duals)
        multiplier = cp.Variable(len(self.b)) if len(self.b) else None
        fconst = -cp.sum(cp.multiply(left_start, self.Mconst))
        for k, m in enumerate(self.Mlinear):
            lhs = -cp.sum(cp.multiply(left_start, m))
            rhs = sum(cp.sum(cp.multiply(z, linear[k]))
                      for z, (_, linear) in zip(duals, self.static_coefficients))
            if multiplier is not None:
                rhs += self.H[:, k] @ multiplier
            equalities.append(lhs == rhs)
        objective = fconst - sum(cp.sum(cp.multiply(z, constant))
                                for z, (constant, _) in zip(duals, self.static_coefficients))
        if multiplier is not None:
            objective += self.b @ multiplier
        problem = cp.Problem(cp.Maximize(objective), equalities + cones)
        start = time.perf_counter()
        kwargs = {"mosek_params": {"MSK_IPAR_NUM_THREADS": 1,
                  "MSK_DPAR_INTPNT_CO_TOL_PFEAS": 1e-8,
                  "MSK_DPAR_INTPNT_CO_TOL_DFEAS": 1e-8,
                  "MSK_DPAR_INTPNT_CO_TOL_REL_GAP": 1e-8}} if solver == "MOSEK" else {}
        try:
            problem.solve(solver=solver, **kwargs)
        except cp.error.SolverError as error:
            return {"status": "solver-error", "error": str(error)}
        result = {"status": problem.status, "seconds": time.perf_counter() - start}
        if problem.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            residual = max(float(np.max(abs(c.violation()))) for c in equalities)
            mineig = min(float(np.linalg.eigvalsh(c.args[0].value).min()) for c in cones)
            result.update(value=float(sign * objective.value), equality_residual=residual,
                          minimum_psd_eigenvalue=mineig,
                          numerically_validated=residual <= 2e-6 and mineig >= -2e-6)
        return result


def run(args):
    start = time.perf_counter()
    intervals, seed_path = intervals_from_run(args.seed_run, args.beta, args.g, 2e-5)
    model = TimeSOS(args.level, args.degree, args.beta, args.g, intervals)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    payload = {"metadata": {"level": args.level, "degree": args.degree, "beta": args.beta, "g": args.g,
        "ambient_size": model.n, "source_size": model.s, "seed_run": seed_path,
        "moment_intervals": intervals, "EEB_used": False, "static_algebra": "audited independent matrix words",
        "KMS": "full ambient reflection, half-circle midpoint invariant",
        "method": "piecewise polynomial Euclidean dual matrix-SOS", "rigorously_certified": False}, "bounds": []}
    for fraction in args.times:
        row = {"tau": args.beta * fraction, "tau_over_beta": fraction}
        for side, sign in (("lower", 1), ("upper", -1)):
            row[side] = model.solve(row["tau"], sign, args.solver)
        payload["bounds"].append(row)
        print(json.dumps(row), flush=True)
        (output / "time-sos.json").write_text(json.dumps(payload, indent=2))
    payload.update(complete=True, total_seconds=time.perf_counter() - start)
    (output / "time-sos.json").write_text(json.dumps(payload, indent=2))
    with (output / "time-bounds.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["tau", "lower", "upper", "lower_status", "upper_status"])
        for row in payload["bounds"]:
            writer.writerow([row["tau"]] + [row[s].get("value", "unresolved") for s in ("lower", "upper")] +
                            [row[s]["status"] for s in ("lower", "upper")])
    print(json.dumps({"complete": True, "seconds": payload["total_seconds"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[6, 8], default=6)
    parser.add_argument("--degree", type=int, choices=[4, 6, 8], default=6)
    parser.add_argument("--beta", type=float, default=1.)
    parser.add_argument("--g", type=float, default=1.)
    parser.add_argument("--times", nargs="+", type=float, default=[.125, .25, .375, .5])
    parser.add_argument("--seed-run", default="D:/CodexRuns/quartic-matsubara/matrix-words-level6-order2-all")
    parser.add_argument("--solver", default="MOSEK")
    parser.add_argument("--output", default="D:/CodexRuns/quartic-matsubara/time-sos-level6-d6")
    args = parser.parse_args()
    if args.beta <= 0 or args.g < 0 or any(t <= 0 or t > .5 for t in args.times):
        parser.error("Require beta>0, g>=0 and 0<tau/beta<=1/2")
    run(args)

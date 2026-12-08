"""Large-N one-matrix Euclidean bootstrap with Fourier Gram moments.

No EEB input, frequency grid for a spectral density, or fixed x2 is used.
The finite Toeplitz and high-frequency-tail conditions are outer relaxations.
"""

from __future__ import annotations

import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path
import time

import cvxpy as cp
import numpy as np
import sympy as sp
from scipy import linalg


def weight(word):
    return sum(1 + a for a in word)


def words(cutoff):
    result = [()]
    for w in result:
        for a in (0, 1):
            if weight(w) + 1 + a <= cutoff:
                result.append(w + (a,))
    return sorted(result, key=lambda w: (weight(w), w))


def label(word):
    return "1" if not word else "".join("X" if a == 0 else "Pi" for a in word)


class Algebra:
    def __init__(self, g):
        self.g = sp.Rational(str(g))
        self.symbols = {}

    def moment(self, word):
        if not word:
            return sp.Integer(1)
        if len(word) % 2:
            return sp.Integer(0)
        return self.symbols.setdefault(word, sp.Symbol(f"mu_{label(word)}", real=True))

    @lru_cache(None)
    def trace(self, word):
        # Matrix multiplication order survives canonical entry commutators.
        # Only cyclic trace identities below perform contractions.
        return self.moment(word)

    def image(self, word):
        result = {}
        for k, a in enumerate(word):
            replacements = [((1,), 1)] if a == 0 else [((0,), 1), ((0, 0, 0), 4 * self.g)]
            for inserted, c in replacements:
                if c:
                    w = word[:k] + inserted + word[k + 1:]
                    result[w] = result.get(w, 0) + c
        return result

    def inner(self, left, right):
        return (-1) ** left.count(1) * self.trace(left[::-1] + right)

    def reverse(self, left, right):
        return (-1) ** left.count(1) * self.trace(right + left[::-1])

    def cyclic(self, word):
        if not word:
            return sp.Integer(0)
        out = self.trace(word) - self.trace(word[1:] + word[:1])
        for k in range(1, len(word)):
            c = word[k] - word[0]
            if c:
                out -= c * self.trace(word[1:k]) * self.trace(word[k + 1:])
        return sp.expand(out)


def independent_rows(equations, symbols):
    augmented = sp.Matrix([
        [sp.expand(e).coeff(s) for s in symbols] +
        [-e.subs(dict.fromkeys(symbols, 0))] for e in equations if e != 0
    ])
    reduced, _ = augmented.rref()
    rows = [list(reduced.row(i)) for i in range(reduced.rows)
            if any(reduced.row(i))]
    for row in rows:
        if not any(row[:-1]) and row[-1] != 0:
            raise ValueError("Inconsistent exact static equalities")
    return rows


@lru_cache(maxsize=8)
def symbolic_model(level, g):
    alg = Algebra(g)
    active = words(level // 2)
    ambient = sorted(set(active).union(*(set(alg.image(w)) for w in active)),
                     key=lambda w: (weight(w), w))
    n = len(ambient)
    indices = [ambient.index(w) for w in active]
    J = np.zeros((n, n))
    for j, w in enumerate(ambient):
        J[ambient.index(w[::-1]), j] = (-1) ** w.count(1)
    D = np.zeros((n, len(active)))
    for j, w in enumerate(active):
        for v, c in alg.image(w).items():
            D[ambient.index(v), j] += float(c)
    M = sp.Matrix(n, n, lambda i, j: alg.inner(ambient[i], ambient[j]))
    B = sp.Matrix(n, n, lambda i, j: alg.reverse(ambient[i], ambient[j]))
    cutoff = 2 * max(map(weight, ambient))
    eq = list(M - M.T) + list(B - B.T)
    for w in words(cutoff):
        eq.append(alg.cyclic(w))
        if weight(w) < cutoff:
            eq.append(sp.expand(sum(c * alg.trace(v) for v, c in alg.image(w).items())))
    # At higher ambient cutoffs factorization becomes nonlinear.  Keep each
    # product as an independent lifted variable, consistently across all rows.
    symbol_weights = {s: weight(w) for w, s in alg.symbols.items()}
    originals = sorted(set().union(*(e.free_symbols for e in list(M) + list(B) + eq)),
                       key=lambda s: (-symbol_weights[s], str(s)))
    linear = [e for e in eq if e != 0 and sp.Poly(e, originals).total_degree() <= 1]
    linear_rows = independent_rows(linear, originals)
    pivots = [next(i for i, c in enumerate(row[:-1]) if c) for row in linear_rows]
    free = [i for i in range(len(originals)) if i not in pivots]
    substitutions = {originals[p]: row[-1] - sum(row[f] * originals[f] for f in free)
                     for p, row in zip(pivots, linear_rows)}
    M = M.subs(substitutions).applyfunc(sp.expand)
    B = B.subs(substitutions).applyfunc(sp.expand)
    eq = [sp.expand(e.subs(substitutions)) for e in eq]
    originals = [originals[i] for i in free]
    lifted = {}

    def lift(e):
        out = 0
        for powers, c in sp.Poly(sp.expand(e), originals).terms():
            if sum(powers) < 2:
                out += c * sp.prod(s ** k for s, k in zip(originals, powers))
            else:
                symbol = lifted.setdefault(powers, sp.Symbol(f"lift_{len(lifted)}", real=True))
                out += c * symbol
        return sp.expand(out)

    M = M.applyfunc(lift)
    B = B.applyfunc(lift)
    eq = [lift(e) for e in eq]
    symbols = originals + list(lifted.values())
    rows = independent_rows(eq, symbols)
    return alg, active, ambient, indices, J, D, M, B, symbols, rows, lifted


class Bootstrap:
    def __init__(self, level=4, order=2, beta=1., g=1., square_interval=None,
                 moment_intervals=None):
        self.level, self.order, self.beta, self.g = level, order, beta, g
        (self.alg, self.active, self.ambient, self.indices, self.J, self.D,
         symbolic_M, symbolic_B, self.symbols, rows, self.lifted) = symbolic_model(level, g)
        self.symbolic_M, self.symbolic_B, self.static_rows = symbolic_M, symbolic_B, rows
        self.n = len(self.ambient)
        conserved_source = linalg.null_space(self.D)
        conserved = np.zeros((self.n, conserved_source.shape[1]))
        conserved[self.indices, :] = conserved_source
        ambient_complement = linalg.null_space(conserved.T)
        source_complement = linalg.null_space(conserved_source.T)
        self.max_mode = 2 * order
        self.x = cp.Variable(len(self.symbols), name="static")
        symbol_index = {s: i for i, s in enumerate(self.symbols)}

        def affine(e):
            e = sp.expand(e)
            if e.free_symbols - set(self.symbols):
                raise ValueError("The static expression contains unretained symbols")
            return float(e.subs(dict.fromkeys(self.symbols, 0))) + sum(
                float(e.coeff(s)) * self.x[i] for s, i in symbol_index.items() if e.has(s))

        self.affine = affine

        def affine_matrix(symbolic):
            entries = list(symbolic)
            constant = np.array([float(e.subs(dict.fromkeys(self.symbols, 0))) for e in entries])
            coefficients = np.array([[float(e.coeff(s)) for s in self.symbols] for e in entries])
            return cp.reshape(constant + coefficients @ self.x, symbolic.shape, order="C")

        self.M, self.B = affine_matrix(symbolic_M), affine_matrix(symbolic_B)
        self.equalities = [sum(float(c) * self.x[i] for i, c in enumerate(row[:-1]) if c)
                           == float(row[-1]) for row in rows]
        self.cones = [self.M >> 0, self.B >> 0]
        self.A = [cp.Variable((self.n, self.n), symmetric=True, name=f"cos_{k}")
                  for k in range(self.max_mode + 1)]
        self.S = [np.zeros((self.n, self.n))] + [
            cp.Variable((self.n, self.n), symmetric=True, name=f"sin_{k}")
            for k in range(1, self.max_mode + 1)]
        self.F = [a + 1j * s for a, s in zip(self.A, self.S)]
        parity = np.array([len(w) % 2 for w in self.ambient])
        parity_mask = (parity[:, None] != parity[None, :]).astype(float)
        jump = (self.B - self.M) / beta
        identity = self.ambient.index(())
        for k, (a, s) in enumerate(zip(self.A, self.S)):
            # KMS holds for the full Fourier matrix, including cross rows.
            self.equalities.extend([a == self.J.T @ a @ self.J,
                                    cp.multiply(parity_mask, a) == 0])
            if k:
                self.equalities.extend([s == -self.J.T @ s @ self.J,
                                        cp.multiply(parity_mask, s) == 0])
            freq = 2 * np.pi * k / beta
            self.equalities.extend([
                -a @ self.D == jump[:, self.indices] - freq * s[:, self.indices],
                -self.D.T @ a == jump[self.indices, :] - freq * s[self.indices, :],
                a[identity, identity] == (1. if k == 0 else 0.),
            ])
            if k:
                self.equalities.extend([
                    -s @ self.D == freq * a[:, self.indices],
                    -self.D.T @ s == freq * a[self.indices, :],
                ])
            # On each adjoint-parity sector the KMS cosine coefficients are PSD.
            if k:
                self.equalities.extend([a @ conserved == 0, s @ conserved == 0])
                self.cones.append(ambient_complement.T @ a @ ambient_complement >> 0)
            else:
                self.cones.append(a >> 0)

        def coeff(k):
            return self.F[k] if k >= 0 else cp.conj(self.F[-k])

        self.toeplitz = cp.bmat([[coeff(b - a) for b in range(self.max_mode + 1)]
                                for a in range(self.max_mode + 1)])
        self.cones.append(self.toeplitz >> 0)
        # Sum-rule remainder is a genuine high-frequency tail, not zero.
        average = (self.M + self.B) / 2
        self.tail = average - self.A[0] - 2 * sum(self.A[1:])
        self.equalities.append(self.tail @ conserved == 0)
        self.cones.append(ambient_complement.T @ self.tail @ ambient_complement >> 0)
        self.contact = -jump[self.indices, :] @ self.D
        self.equalities.append(self.contact == self.contact.T)
        self.cones.append(source_complement.T @ self.contact @ source_complement >> 0)
        coefficient = beta ** 2 / (2 * np.pi ** 2) * (
            np.pi ** 2 / 6 - sum(1 / k ** 2 for k in range(1, self.max_mode + 1)))
        self.cones.append(source_complement.T @ (coefficient * self.contact -
            self.tail[np.ix_(self.indices, self.indices)]) @ source_complement >> 0)
        self.full_psd_matrices = [self.M, self.B, self.toeplitz, self.tail, self.contact,
            coefficient * self.contact - self.tail[np.ix_(self.indices, self.indices)]] + self.A
        self.constraints = self.equalities + self.cones
        self.x2 = self.M[self.ambient.index((0,)), self.ambient.index((0,))]
        self.square_interval = square_interval
        self.moment_intervals = dict(moment_intervals or {})
        if square_interval is not None:
            self.moment_intervals["mu_XX"] = square_interval
        if self.moment_intervals:
            for powers, lifted_symbol in self.lifted.items():
                factors = [(s, power) for s, power in zip(self.symbols, powers) if power]
                if sum(powers) != 2 or any(str(s) not in self.moment_intervals for s, _ in factors):
                    raise ValueError(f"Missing intervals for lifted product {factors}")
                t = self.x[symbol_index[lifted_symbol]]
                if len(factors) == 1:
                    s, _ = factors[0]
                    value = self.x[symbol_index[s]]
                    lower, upper = self.moment_intervals[str(s)]
                    self.cones.extend([cp.bmat([[1., value], [value, t]]) >> 0,
                        cp.reshape((lower + upper) * value - lower * upper - t,
                                   (1, 1), order="C") >> 0])
                else:
                    (s, _), (v, _) = factors
                    a, b = self.x[symbol_index[s]], self.x[symbol_index[v]]
                    la, ua = self.moment_intervals[str(s)]
                    lb, ub = self.moment_intervals[str(v)]
                    slacks = [t - la * b - lb * a + la * lb,
                              t - ua * b - ub * a + ua * ub,
                              ua * b + lb * a - ua * lb - t,
                              la * b + ub * a - la * ub - t]
                    self.cones.extend(cp.reshape(v, (1, 1), order="C") >> 0 for v in slacks)
            for name, (lower, upper) in self.moment_intervals.items():
                value = self.x[symbol_index[sp.Symbol(name, real=True)]]
                self.cones.extend([cp.reshape(value - lower, (1, 1), order="C") >> 0,
                                   cp.reshape(upper - value, (1, 1), order="C") >> 0])
            self.constraints = self.equalities + self.cones
        self.objective_static = cp.Parameter(value=0.)
        self.objective_x = cp.Parameter(len(self.symbols), value=np.zeros(len(self.symbols)))
        self.objective_offset = cp.Parameter(value=0.)
        self.objective_A = [cp.Parameter((self.n, self.n), value=np.zeros((self.n, self.n)))
                            for _ in self.A]
        self.objective_S = [cp.Parameter((self.n, self.n), value=np.zeros((self.n, self.n)))
                            for _ in self.S[1:]]
        objective = self.objective_static * self.x2 + self.objective_x @ self.x + self.objective_offset + sum(
            cp.sum(cp.multiply(q, a)) for q, a in zip(self.objective_A, self.A)) + sum(
            cp.sum(cp.multiply(q, s)) for q, s in zip(self.objective_S, self.S[1:]))
        self.problem = cp.Problem(cp.Minimize(objective), self.constraints)
        self.linear_problem = cp.Problem(cp.Minimize(objective), self.equalities)
        data, _, _ = self.linear_problem.get_problem_data(cp.SCIPY)
        matrix = data["A"].toarray()
        # Economy SVD avoids the quadratic row-space allocation at higher levels.
        full = matrix.shape[0] < matrix.shape[1]
        try:
            u, singular, vh = linalg.svd(matrix, full_matrices=full)
        except linalg.LinAlgError:
            # QR-iteration SVD is more robust on redundant frequency equalities.
            u, singular, vh = linalg.svd(matrix, full_matrices=full, lapack_driver="gesvd")
        rank = int(np.sum(singular > singular[0] * 1e-11))
        self.linear_particular = vh[:rank].T @ ((u[:, :rank].T @ data["b"]) / singular[:rank])
        self.linear_null = vh[rank:].T
        if np.max(abs(matrix @ self.linear_particular - data["b"])) > 1e-8:
            raise ValueError("Inconsistent frequency equalities")

    def solve(self, target=None, sign=1, solver="MOSEK"):
        self.objective_static.value = sign if target is None else 0.
        self.objective_x.value = np.zeros(len(self.symbols))
        self.objective_offset.value = 0.
        for q in self.objective_A + self.objective_S:
            q.value = np.zeros((self.n, self.n))
        if target is None:
            expr = self.x2
        elif target[0] == "static":
            symbolic = sp.expand(target[1])
            self.objective_x.value = sign * np.array([float(symbolic.coeff(s)) for s in self.symbols])
            self.objective_offset.value = sign * float(symbolic.subs(dict.fromkeys(self.symbols, 0)))
            expr = cp.Expression.cast_to_const(self.affine(symbolic))
        elif target[0] == "fourier-sum":
            _, weights, i, j = target
            if len(weights) != len(self.A):
                raise ValueError("Fourier objective does not match the mode cutoff")
            for q, coefficient in zip(self.objective_A, weights):
                q.value[i, j] = sign * coefficient
            expr = sum(coefficient * a[i, j] for coefficient, a in zip(weights, self.A))
        else:
            part, k, i, j = target
            variables = self.A if part == "real" else self.S
            parameters = self.objective_A if part == "real" else [None] + self.objective_S
            parameters[k].value[i, j] = sign
            expr = variables[k][i, j]
        problem = self.problem
        linear_data, _, _ = self.linear_problem.get_problem_data(cp.SCIPY)
        objective_vector = linear_data["c"]
        if np.max(abs(objective_vector @ self.linear_null), initial=0.) < 1e-10:
            return {"status": "linear-equality", "value": float(
                sign * (objective_vector @ self.linear_particular + self.objective_offset.value))}
        kwargs = {"verbose": False, "warm_start": True}
        if solver == "MOSEK":
            kwargs["mosek_params"] = {"MSK_IPAR_NUM_THREADS": 1,
                "MSK_DPAR_INTPNT_CO_TOL_PFEAS": 1e-8,
                "MSK_DPAR_INTPNT_CO_TOL_DFEAS": 1e-8,
                "MSK_DPAR_INTPNT_CO_TOL_REL_GAP": 1e-8}
        start = time.perf_counter()
        try:
            problem.solve(solver=solver, **kwargs)
        except cp.error.SolverError as error:
            if solver != "MOSEK":
                return {"status": "solver-error", "error": str(error)}
            kwargs["mosek_params"].update({"MSK_IPAR_INTPNT_SOLVE_FORM": "MSK_SOLVE_DUAL",
                "MSK_DPAR_INTPNT_CO_TOL_PFEAS": 1e-7,
                "MSK_DPAR_INTPNT_CO_TOL_DFEAS": 1e-7,
                "MSK_DPAR_INTPNT_CO_TOL_REL_GAP": 1e-7})
            try:
                problem.solve(solver=solver, **kwargs)
            except cp.error.SolverError as retry_error:
                return {"status": "solver-error", "error": str(retry_error)}
        out = {"status": problem.status, "seconds": time.perf_counter() - start}
        if problem.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            out.update(value=float(expr.value),
                       equality_residual=max(float(np.max(np.abs(c.violation()))) for c in self.equalities),
                       minimum_psd_eigenvalue=min(float(np.min(np.linalg.eigvalsh(
                           np.asarray(matrix.value)))) for matrix in
                           self.full_psd_matrices + [c.args[0] for c in self.cones]))
            out["numerically_validated"] = (out["equality_residual"] <= 2e-6 and
                                            out["minimum_psd_eigenvalue"] >= -2e-6)
        return out

    def witness(self, x2, solver):
        fixed = self.x2 == x2
        problem = cp.Problem(cp.Minimize(cp.trace(self.M)), self.constraints + [fixed])
        try:
            problem.solve(solver=solver, mosek_params={"MSK_IPAR_NUM_THREADS": 1})
        except cp.error.SolverError as error:
            return {"status": "solver-error", "error": str(error)}
        result = {"status": problem.status, "physical_unique_solution": False}
        if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return result
        residual = max(float(np.max(abs(c.violation()))) for c in self.equalities + [fixed])
        mineig = min(float(np.linalg.eigvalsh(matrix.value).min()) for matrix in
                     self.full_psd_matrices + [c.args[0] for c in self.cones])
        result.update(x2=float(self.x2.value), equality_residual=residual,
                      minimum_psd_eigenvalue=mineig,
                      numerically_validated=residual <= 2e-6 and mineig >= -2e-6,
                      M0=self.M.value.tolist(), Mbeta=self.B.value.tolist(),
                      F_real=[a.value.tolist() for a in self.A],
                      F_imag=[np.asarray(s if k == 0 else s.value).tolist() for k, s in enumerate(self.S)],
                      static_symbols={str(s): float(v) for s, v in zip(self.symbols, self.x.value)})
        gaps = {}
        for powers, symbol in self.lifted.items():
            product = np.prod([self.x.value[i] ** power for i, power in enumerate(powers) if power])
            gaps[str(symbol)] = float(self.x.value[self.symbols.index(symbol)] - product)
        if gaps:
            result["lifted_factorization_gaps"] = gaps
            if len(gaps) == 1:
                result["square_factorization_gap"] = next(iter(gaps.values()))
        return result

    def forced_zero(self, part, k, i, j):
        if part == "imag" and k == 0:
            return True
        ri, rj = np.argmax(abs(self.J[:, i])), np.argmax(abs(self.J[:, j]))
        factor = self.J[ri, i] * self.J[rj, j] * (1 if part == "real" else -1)
        return (sorted((int(ri), int(rj))) == sorted((i, j)) and factor == -1) or (
            k > 0 and (i == 0 or j == 0))


def run(args):
    started = time.perf_counter()
    envelope_history = []
    if args.auto_envelope:
        base = Bootstrap(4, args.order, args.beta, args.g)
        lower, upper = base.solve(None, 1, args.solver), base.solve(None, -1, args.solver)
        if not all(r.get("numerically_validated") for r in (lower, upper)):
            raise RuntimeError(f"Cannot seed an interval from level 4: {lower}, {upper}")
        args.x2_interval = [lower["value"] - 2e-5, upper["value"] + 2e-5]
        args.interval_source = "automatically computed Matsubara level-4 bounds, padded by 2e-5"
        envelope_history.append({"level": 4, "lower": lower, "upper": upper})
        for _ in range(args.envelope_refinements):
            trial = Bootstrap(6, args.order, args.beta, args.g, args.x2_interval)
            lower, upper = trial.solve(None, 1, args.solver), trial.solve(None, -1, args.solver)
            envelope_history.append({"level": 6, "interval": args.x2_interval,
                                     "lower": lower, "upper": upper})
            print(json.dumps({"envelope_refinement": envelope_history[-1]}), flush=True)
            if not all(r.get("numerically_validated") for r in (lower, upper)):
                break
            args.x2_interval = [max(args.x2_interval[0], lower["value"] - 2e-5),
                                min(args.x2_interval[1], upper["value"] + 2e-5)]
    model = Bootstrap(args.level, args.order, args.beta, args.g, args.x2_interval)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    metadata = {"model": "large-N ungauged quartic one-matrix QM",
        "hamiltonian": "N Tr(P^2/2+X^2/2+g X^4)", "Pi": "-iP",
        "trace_normalization": "tr=Tr/N, tr(1)=1, [X_ij,P_kl]=i delta_il delta_jk/N",
        "beta": args.beta, "g": args.g, "level": args.level,
        "fourier_test_order": args.order, "maximum_mode": model.max_mode,
        "frequency_convention": "F_n=beta^-1 integral exp(-i*2*pi*n*tau/beta) M(tau) dtau",
        "active_words": [label(w) for w in model.active],
        "ambient_words": [label(w) for w in model.ambient],
        "static_symbols": [str(s) for s in model.symbols],
        "lifted_products": len(model.lifted), "EEB_used": False,
        "static_algebra": "independent matrix words; cyclic contact identities; no adjacent matrix reordering",
        "x2_interval": args.x2_interval, "x2_interval_source": args.interval_source,
        "square_envelope_maximum_gap": (None if args.x2_interval is None else
                                        (args.x2_interval[1] - args.x2_interval[0]) ** 2 / 4),
        "envelope_history": envelope_history,
        "bounds_are_rigorously_certified": False,
        "published_x2_band_used": False, "unretained_modes_set_to_zero": False,
        "toeplitz_dimension": model.n * (model.max_mode + 1),
        "assembly_seconds": time.perf_counter() - started}
    print(json.dumps(metadata), flush=True)
    existing = {}
    if args.resume and (out / "bounds.json").exists():
        previous = json.loads((out / "bounds.json").read_text())
        for key in ("level", "beta", "g", "maximum_mode", "x2_interval", "static_algebra"):
            if previous["metadata"].get(key) != metadata.get(key):
                raise ValueError(f"Cannot resume with changed {key}")
        existing = {(r["n"], r["left"], r["right"], r["part"]): r for r in previous["bounds"]}
    results = []
    pairs = [(model.ambient.index((0,)), model.ambient.index((0,)))] if args.target == "xx" else [
        (i, j) for i in range(model.n) for j in range(i, model.n)
        if len(model.ambient[i]) % 2 == len(model.ambient[j]) % 2]
    modes = [n for n in args.modes if 0 <= n <= model.max_mode]
    for n in modes:
        for i, j in pairs:
            for part, variables in (("real", model.A), ("imag", model.S)):
                row = {"n": n, "omega": 2 * np.pi * n / args.beta,
                       "left": label(model.ambient[i]), "right": label(model.ambient[j]), "part": part}
                previous = existing.get((n, row["left"], row["right"], part), {})
                for name, sign in (("lower", 1), ("upper", -1)):
                    old = previous.get(name, {})
                    if old.get("status") in ("exact-symmetry", "linear-equality", "unbounded") or old.get("numerically_validated"):
                        row[name] = old
                    else:
                        row[name] = ({"status": "exact-symmetry", "value": 0.}
                                     if model.forced_zero(part, n, i, j) else
                                     model.solve((part, n, i, j), sign, args.solver))
                results.append(row)
                print(json.dumps(row), flush=True)
                (out / "bounds.json").write_text(json.dumps({"metadata": metadata, "bounds": results}, indent=2))
    static = {name: model.solve(None, sign, args.solver)
              for name, sign in (("lower", 1), ("upper", -1))}
    payload = {"metadata": metadata, "bounds": results, "x2": static}
    if all(r.get("numerically_validated") for r in static.values()):
        payload["joint_relaxation_witness"] = model.witness(
            (static["lower"]["value"] + static["upper"]["value"]) / 2, args.solver)
    (out / "bounds.json").write_text(json.dumps(payload, indent=2))
    with (out / "bounds.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["n", "omega", "left", "right", "part", "lower", "upper", "lower_status", "upper_status"])
        for row in results:
            writer.writerow([row[k] for k in ("n", "omega", "left", "right", "part")] +
                [row[name].get("value", "") for name in ("lower", "upper")] +
                [row[name]["status"] for name in ("lower", "upper")])
    print(json.dumps({"x2": static, "total_seconds": time.perf_counter() - started}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[4, 6], default=4)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--beta", type=float, default=1.)
    parser.add_argument("--g", type=float, default=1.)
    parser.add_argument("--modes", type=int, nargs="+", default=[0, 1, 2])
    parser.add_argument("--target", choices=["xx", "all"], default="xx")
    parser.add_argument("--solver", default="MOSEK")
    parser.add_argument("--output", default="D:/CodexRuns/quartic-matsubara/matrix-words-level4-order2")
    parser.add_argument("--x2-interval", type=float, nargs=2)
    parser.add_argument("--interval-source", default=None)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--auto-envelope", action="store_true")
    parser.add_argument("--envelope-refinements", type=int, default=2)
    args = parser.parse_args()
    if args.order < 1 or args.beta <= 0 or args.g < 0:
        parser.error("order>=1, beta>0 and g>=0 are required")
    if args.x2_interval and (args.x2_interval[0] >= args.x2_interval[1] or not args.interval_source):
        parser.error("An ordered x2 interval and its source are required")
    if args.auto_envelope and (args.level != 6 or args.x2_interval or args.resume):
        parser.error("auto-envelope requires level 6, no supplied interval, and no resume")
    if not 0 <= args.envelope_refinements <= 4:
        parser.error("envelope-refinements must lie between 0 and 4")
    run(args)

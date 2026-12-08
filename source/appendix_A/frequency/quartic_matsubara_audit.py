"""Independent spectral audit of the universal Fourier/KMS constraints.

The scalar oscillator here tests signs and positivity, not the planar matrix
model's interacting moments. No spectral data enter the bootstrap solver.
"""

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
import sympy as sp

from quartic_mqm_matsubara import Algebra, Bootstrap, symbolic_model, words
from quartic_mqm_spectral_moments import add_frequency_enclosures, spectral_targets
from quartic_mqm_fourier_reconstruction import add_tail_enclosures


def planar_gaussian_audit(level, modes=4, beta=1.):
    alg = Algebra(0)
    (_, active, ambient, indices, J, D, _, _, _, _, _) = symbolic_model(level, 0)
    v = .5 / np.tanh(beta / 2)
    covariance = np.array([[v, .5], [-.5, -v]])

    @lru_cache(None)
    def wick(word):
        if not word:
            return 1.
        if len(word) % 2:
            return 0.
        return sum(covariance[word[0], word[k]] * wick(word[1:k]) * wick(word[k + 1:])
                   for k in range(1, len(word), 2))

    static_error = 0.
    for w in words(2 * max(map(lambda w: sum(1 + a for a in w), ambient))):
        cyclic = wick(w) - wick(w[1:] + w[:1]) if w else 0.
        for k in range(1, len(w)):
            cyclic -= (w[k] - w[0]) * wick(w[1:k]) * wick(w[k + 1:])
        stationary = sum(float(c) * wick(t) for t, c in alg.image(w).items())
        static_error = max(static_error, abs(cyclic), abs(stationary))

    cross_plus = np.array([[.5, .5], [.5, .5]]) @ covariance
    cross_minus = np.array([[.5, -.5], [-.5, .5]]) @ covariance

    def product(left, right):
        out = {}
        for p, a in left.items():
            for q, b in right.items():
                out[p + q] = out.get(p + q, 0.) + a * b
        return out

    @lru_cache(None)
    def timed_wick(word):
        if not word:
            return {0: 1.}
        if len(word) % 2:
            return {}
        out = {}
        a, ta = word[0]
        for k in range(1, len(word), 2):
            b, tb = word[k]
            pair = {0: covariance[a, b]} if ta == tb else {
                1: cross_plus[a, b], -1: cross_minus[a, b]}
            term = product(pair, product(timed_wick(word[1:k]), timed_wick(word[k + 1:])))
            for exponent, coefficient in term.items():
                out[exponent] = out.get(exponent, 0.) + coefficient
        return out

    n = len(ambient)
    M, B = np.zeros((n, n)), np.zeros((n, n))
    F = [np.zeros((n, n), complex) for _ in range(modes + 1)]
    for i, left in enumerate(ambient):
        for j, right in enumerate(ambient):
            timed = tuple((a, 1) for a in left[::-1]) + tuple((a, 0) for a in right)
            poly = timed_wick(timed)
            sign = (-1) ** left.count(1)
            M[i, j] = sign * sum(poly.values())
            B[i, j] = sign * sum(c * np.exp(beta * exponent) for exponent, c in poly.items())
            for k in range(modes + 1):
                freq = 2 * np.pi * k / beta
                F[k][i, j] = sign * sum(c * (1 if k == 0 else 0) if exponent == 0 else
                    c * np.expm1(beta * exponent) / (beta * (exponent - 1j * freq))
                    for exponent, c in poly.items())
    jump = (B - M) / beta
    tail = (M + B) / 2 - F[0].real - 2 * sum(f.real for f in F[1:])
    contact = -jump[indices, :] @ D
    coefficient = beta ** 2 / (2 * np.pi ** 2) * (
        np.pi ** 2 / 6 - sum(1 / k ** 2 for k in range(1, modes + 1)))
    toeplitz = np.block([[F[b - a] if b >= a else F[a - b].conj()
                         for b in range(modes + 1)] for a in range(modes + 1)])
    matrices = [M, B, toeplitz, tail, contact,
                coefficient * contact - tail[np.ix_(indices, indices)]] + [f.real for f in F]
    mineig = min(float(np.linalg.eigvalsh((m + m.conj().T) / 2).min()) for m in matrices)
    eom_error = max(float(np.max(abs(-f @ D - jump[:, indices] -
        1j * 2 * np.pi * k / beta * f[:, indices]))) for k, f in enumerate(F))
    kms_error = max(float(np.max(abs(f - J.T @ f.conj() @ J))) for f in F)
    assembled = Bootstrap(level, modes // 2, beta, 0, moment_intervals={
        "mu_XX": (.9 * v, 1.1 * v), "mu_XXXX": (1.8 * v ** 2, 2.2 * v ** 2)})
    families = {name: spectral_targets(assembled, tuple(0 for _ in name))
                for name in ("X", "XX", "XXX")}
    add_frequency_enclosures(assembled, families)
    add_tail_enclosures(assembled, families)
    symbol_values = {s: wick(w) for w, s in assembled.alg.symbols.items()}
    for powers, symbol in assembled.lifted.items():
        symbol_values[symbol] = np.prod([symbol_values[s] ** power
            for s, power in zip(assembled.symbols, powers) if power])
    assembled.x.value = np.array([symbol_values[s] for s in assembled.symbols])
    for k, f in enumerate(F):
        assembled.A[k].value = (f.real + f.real.T) / 2
        if k:
            assembled.S[k].value = (f.imag + f.imag.T) / 2
    implementation_error = max(float(np.max(abs(c.violation()))) for c in assembled.equalities)
    implementation_mineig = min(float(np.linalg.eigvalsh(c.args[0].value).min()) for c in assembled.cones)
    spectral_values = {k: assembled.affine(expression) for k, expression in families["X"]["targets"].items()}
    spectral_error = max(abs(float(value.value if hasattr(value, "value") else value) -
                             (v if k % 2 == 0 else .5)) for k, value in spectral_values.items())
    constant_objective = assembled.solve(("static", families["X"]["targets"][1]))
    constant_error = abs(constant_objective["value"] - .5)
    output = {"test": "planar harmonic Gaussian noncrossing Wick kernel", "level": level,
              "static_cyclic_and_stationarity_error": static_error,
              "eom_error": eom_error, "kms_error": kms_error,
              "minimum_psd_eigenvalue": mineig,
              "assembled_program_equality_error": implementation_error,
              "assembled_program_minimum_cone_eigenvalue": implementation_mineig,
              "harmonic_spectral_moment_error": float(abs(spectral_error)),
              "constant_spectral_objective_error": constant_error,
              "passed": max(static_error, eom_error, kms_error, implementation_error,
                            abs(spectral_error), constant_error) < 1e-9 and
                        min(mineig, implementation_mineig) > -1e-9}
    return output


def spectral_audit(g, level=6, modes=8, dimension=64, beta=1.):
    (_, active, ambient, indices, J, D, symbolic_M, symbolic_B,
     _, _, _) = symbolic_model(level, g)
    exact_reverse = symbolic_B - sp.Matrix(J.astype(int)).T * symbolic_M.T * sp.Matrix(J.astype(int))
    assert all(sp.expand(e) == 0 for e in exact_reverse)
    ladder = np.diag(np.sqrt(np.arange(1, dimension)), 1)
    X = (ladder + ladder.T) / np.sqrt(2)
    Pi = (ladder.T - ladder) / np.sqrt(2)
    # At g=0 use the exact oscillator energies, avoiding cutoff boundary terms.
    H = np.diag(np.arange(dimension) + .5) if g == 0 else -Pi @ Pi / 2 + X @ X / 2 + g * np.linalg.matrix_power(X, 4)
    energies, U = np.linalg.eigh(H)
    p = np.exp(-beta * (energies - energies.min()))
    p /= p.sum()
    operators = []
    for w in ambient:
        op = np.eye(dimension)
        for letter in w:
            op = op @ (X if letter == 0 else Pi)
        operators.append(U.T @ op @ U)
    # v[i,a,b] is O_i[b,a], so M(tau) uses p[a] exp((Ea-Eb)tau).
    v = np.array(operators).transpose(0, 2, 1)
    delta = energies[:, None] - energies[None, :]

    def gram(weights):
        return np.einsum("iab,jab,ab->ij", v, v, weights)

    M = gram(np.broadcast_to(p[:, None], delta.shape))
    B = gram(np.broadcast_to(p[None, :], delta.shape))
    F = []
    for k in range(modes + 1):
        freq = 2 * np.pi * k / beta
        mask = abs(delta) < 1e-12
        factors = np.zeros_like(delta, dtype=complex)
        np.divide(p[None, :] - p[:, None], beta * (delta - 1j * freq),
                  out=factors, where=~mask if k == 0 else np.ones_like(mask))
        if k == 0:
            factors[mask] = np.broadcast_to(p[:, None], delta.shape)[mask]
        F.append(gram(factors))
    jump = (B - M) / beta
    eom_error = max(np.max(abs(-f @ D - jump[:, indices] -
                              1j * 2 * np.pi * k / beta * f[:, indices]))
                    for k, f in enumerate(F))
    kms_error = max(np.max(abs(f - J.T @ f.conj() @ J)) for f in F)
    reverse_error = float(np.max(abs(B - J.T @ M @ J)))
    toeplitz = np.block([[F[b - a] if b >= a else F[a - b].conj()
                         for b in range(modes + 1)] for a in range(modes + 1)])
    tail = (M + B) / 2 - F[0].real - 2 * sum(f.real for f in F[1:])
    contact = -jump[indices, :] @ D
    coefficient = beta ** 2 / (2 * np.pi ** 2) * (
        np.pi ** 2 / 6 - sum(1 / k ** 2 for k in range(1, modes + 1)))
    slack = coefficient * contact - tail[np.ix_(indices, indices)]

    remainder_slacks = []
    for power in (1, 2, 3):
        operator = np.linalg.matrix_power(U.T @ X @ U, power)
        spectral_weights = p[:, None] * operator.T ** 2
        spectral_moments = {k: float(np.sum(spectral_weights * (-delta) ** k))
                            for k in (1, 3, 5, 7)}
        for k in range(1, modes + 1):
            z = (2 * np.pi * k / beta) ** 2
            partial = 0.
            scaled_fourier = z / 2 * np.sum((p[None, :] - p[:, None]) * operator.T ** 2 /
                                          (delta - 1j * np.sqrt(z))).real
            for j, moment in enumerate((1, 3, 5, 7)):
                partial += (-1) ** j * spectral_moments[moment] / z ** j
                remainder_slacks.append((partial - scaled_fourier) * (-1) ** j)

    def mineig(matrix):
        return float(np.linalg.eigvalsh((matrix + matrix.conj().T) / 2).min())

    output = {"g": g, "level": level, "modes": modes, "dimension": dimension,
              "exact_symbolic_reverse_mapping": True, "eom_error": float(eom_error),
              "kms_error": float(kms_error), "reverse_error": reverse_error,
              "minimum_toeplitz_eigenvalue": mineig(toeplitz),
              "minimum_cosine_eigenvalue": min(mineig(f.real) for f in F),
              "minimum_tail_eigenvalue": mineig(tail),
              "minimum_contact_eigenvalue": mineig(contact),
              "minimum_tail_upper_slack_eigenvalue": mineig(slack),
              "stieltjes_remainder_tests": len(remainder_slacks),
              "minimum_stieltjes_remainder_slack": float(min(remainder_slacks))}
    if g == 0:
        x = ambient.index((0,))
        output["analytic_xx_error"] = float(max(abs(f[x, x] - 1 / (
            beta * (1 + (2 * np.pi * k / beta) ** 2))) for k, f in enumerate(F)))
        output["analytic_static_x2_error"] = float(abs(M[x, x] - .5 / np.tanh(beta / 2)))
    errors = [v for k, v in output.items() if k.endswith("error")]
    eigenvalues = [v for k, v in output.items() if k.startswith("minimum_")]
    output["passed"] = max(errors) < 1e-6 and min(eigenvalues) > -1e-6
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="D:/CodexRuns/quartic-matsubara/audit.json")
    args = parser.parse_args()
    results = [spectral_audit(g, level) for g in (0, 1) for level in (4, 6)] + [
        planar_gaussian_audit(level, modes=2 if level == 8 else 4) for level in (4, 6, 8)]
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2), flush=True)
    assert all(r["passed"] for r in results), "Universal frequency constraint audit failed"

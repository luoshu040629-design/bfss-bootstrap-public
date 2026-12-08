"""Check inverse Fourier tails independently against thermal transition sums."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import zeta

from quartic_mqm_fourier_reconstruction import contact_tail, remainder_bound
from quartic_mqm_time_sos import TimeSOS


def transition_test(g, dimension=64, beta=1.):
    ladder = np.diag(np.sqrt(np.arange(1, dimension)), 1)
    X = (ladder + ladder.T) / np.sqrt(2)
    P = 1j * (ladder.T - ladder) / np.sqrt(2)
    H = np.real_if_close(P @ P / 2 + X @ X / 2 + g * np.linalg.matrix_power(X, 4))
    if g == 0:
        H = np.diag(np.arange(dimension) + .5)
    energies, vectors = np.linalg.eigh(H)
    p = np.exp(-beta * (energies - energies.min()))
    p /= p.sum()
    operator = vectors.conj().T @ X @ vectors
    squared = np.abs(operator.T) ** 2
    omega = energies[None, :] - energies[:, None]
    weights = p[:, None] * squared
    difference = p[:, None] - p[None, :]
    s3 = float(np.sum(weights * omega ** 3))
    s0 = float(weights.sum())
    taus = np.linspace(0, beta, 101)
    exact = np.array([np.sum(squared * np.exp(
        -beta * (energies[:, None] - energies.min()) - tau * omega)) /
        np.sum(np.exp(-beta * (energies-energies.min()))) for tau in taus])
    zero_factor = np.empty_like(omega)
    mask = abs(omega) > 1e-12
    np.divide(difference, beta * omega, out=zero_factor, where=mask)
    zero_factor[~mask] = np.broadcast_to(p[:, None], omega.shape)[~mask]
    f0 = float(np.sum(squared * zero_factor))
    rows = []
    for cutoff in (2, 4, 8):
        frequencies = 2 * np.pi * np.arange(1, cutoff+1) / beta
        f = np.array([np.sum(squared * difference / (beta * (omega + 1j * nu))).real
                      for nu in frequencies])
        raw = f0 + 2 * (np.cos(taus[:, None] * frequencies) @ f)
        corrected = raw + contact_tail(beta, cutoff, taus)
        bound = float(remainder_bound(beta, cutoff, s3))
        error = float(np.max(abs(corrected-exact)))
        tail = s0 - f0 - 2 * f.sum()
        partial = 0.
        slacks = []
        for j, k in enumerate((1, 3, 5, 7)):
            moment = float(np.sum(weights * omega ** k))
            partial += 4 / beta * (-1)**j * moment * (beta / (2*np.pi))**(2*j+2) * zeta(2*j+2, cutoff+1)
            slacks.append(float((partial-tail) * (-1)**j))
        assert error <= bound + 1e-10 and min(slacks) >= -1e-10
        rows.append({'cutoff':cutoff, 'raw_maximum_error':float(np.max(abs(raw-exact))),
                     'corrected_maximum_error':error, 'uniform_remainder_bound':bound,
                     'minimum_tail_stieltjes_slack':min(slacks)})
    return {'test':'explicit scalar thermal transition sums', 'g':g, 'rows':rows, 'passed':True}


def time_test():
    beta = 1.
    v = .5 / np.tanh(beta/2)
    model = TimeSOS(6, 6, beta, 0., {'mu_XX':[v-1e-7,v+1e-7],
                                  'mu_XXXX':[2*v*v-1e-7,2*v*v+1e-7]})
    rows = []
    for tau in (.25, .5):
        exact = np.cosh(tau-beta/2)/(2*np.sinh(beta/2))
        lower, upper = model.solve(tau, 1), model.solve(tau, -1)
        assert lower.get('numerically_validated') and upper.get('numerically_validated')
        assert lower['value'] <= exact+1e-6 and upper['value'] >= exact-1e-6
        assert upper['value'] - lower['value'] < 1e-4
        rows.append({'tau':tau, 'exact':float(exact), 'lower':lower, 'upper':upper})
    return {'test':'harmonic independent time-domain SOS dual', 'rows':rows, 'passed':True}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', default='D:/CodexRuns/quartic-matsubara/reconstruction-audit.json')
    args = parser.parse_args()
    results = [transition_test(g) for g in (0, 1)] + [time_test()]
    Path(args.output).write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2), flush=True)

"""
Series 7 - Ex. 1: strong order of Euler-Maruyama (1/2) and Milstein (1) for the GBM
dX = lam X dt + mu X dW, lam = 2, mu = 1, X0 = 1, T = 1, dt = 2^-i (i = 5..10), M = 1e4.
Exact: X_T = X0 exp((lam - mu^2/2) T + mu W_T), on the SAME Brownian path.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, lam, mu, M = 2026, 1.0, 1.0, 2.0, 1.0, 10**4
f = lambda x: lam * x; g = lambda x: mu * x; dg = lambda x: mu + 0 * x
rng = np.random.default_rng(seed)
dts = np.array([2.0**-i for i in range(5, 11)])
h = dts[-1]; dW = bm.increments(M, int(round(T / h)), h, rng)
XT = X0 * np.exp((lam - mu**2 / 2) * T + mu * dW.sum(axis=1))
err = {"Euler-Maruyama": [], "Milstein": []}
for dt in dts:
    dWc = bm.coarsen(dW, int(round(dt / h)))
    err["Euler-Maruyama"].append(cv.strong_error(XT, sc.simulate(sc.em_step, X0, dWc, dt, f, g)))
    err["Milstein"].append(cv.strong_error(XT, sc.simulate(sc.milstein_step, X0, dWc, dt, f, g, dg)))
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5, 1), ylabel=r"$E|X_T-Y_N|$", title="Strong error, GBM",
                    filename=str(pathlib.Path(__file__).parent / "figures" / "em_milstein_strong.png"))

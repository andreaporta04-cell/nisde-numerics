"""
Series 7 - Ex. 3: dX = -X/2 dt + X dW1 + X dW2, X0 = 1 on [0,1]   (2 independent BMs).
Commutative noise: L^1 sigma^2 = sigma^1 d sigma^2/dx = x = L^2 sigma^1  -> Milstein WITHOUT Levy areas:
    X_{n+1} = X_n [1 - dt/2 + dW1 + dW2 + (dW1^2 - dt)/2 + (dW2^2 - dt)/2 + dW1 dW2]
(I(1,2) + I(2,1) = dW1 dW2, so the unknown Levy area cancels).
Exact: X_t = exp(-3t/2 + W1_t + W2_t).  dt = 2^-i, i = 2..8, M = 1e4.  Strong order 1 (EM: 1/2).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, convergence as cv

seed, T, X0, M = 2026, 1.0, 1.0, 10**4
rng = np.random.default_rng(seed)
dts = np.array([2.0**-i for i in range(2, 9)])
h = dts[-1]; N = int(round(T / h))
dW1, dW2 = bm.increments(M, N, h, rng), bm.increments(M, N, h, rng)
XT = X0 * np.exp(-1.5 * T + dW1.sum(axis=1) + dW2.sum(axis=1))
err = {"Milstein": [], "Euler-Maruyama": []}
for dt in dts:
    r = int(round(dt / h)); a1, a2 = bm.coarsen(dW1, r), bm.coarsen(dW2, r)
    mil = X0 * np.prod(1 - dt / 2 + a1 + a2 + (a1**2 - dt) / 2 + (a2**2 - dt) / 2 + a1 * a2, axis=1)
    em = X0 * np.prod(1 - dt / 2 + a1 + a2, axis=1)
    err["Milstein"].append(cv.strong_error(XT, mil)); err["Euler-Maruyama"].append(cv.strong_error(XT, em))
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5, 1), ylabel=r"$E|X_T-Y_N|$", title="Commutative noise (2 BMs)",
                    filename=str(pathlib.Path(__file__).parent / "figures" / "milstein_commutative.png"))

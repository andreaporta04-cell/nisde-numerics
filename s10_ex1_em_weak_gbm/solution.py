"""
Series 10 - Ex. 1: weak order 1 of Euler-Maruyama for dX = lam X dt + mu X dW,
lam = 2, mu = 1, X0 = 1, T = 1,  e_w = |E[Y_N] - E[X_T]|,  E[X_T] = X0 e^{lam T}.

Three estimates of the SAME quantity:
 (a) naive Monte Carlo:      |mean(Y_N) - e^{lam T}|           -> drowned in MC noise!
 (b) coupled (control var.): |mean(Y_N - X_T)|, X_T exact on the same path
                               (E[X_T] is known, and Y_N - X_T has a much smaller variance)
 (c) exact:                  E[Y_N] = X0 (1 + lam dt)^N   (linear SDE: E of the EM recursion)
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, lam, mu, M = 2026, 1.0, 1.0, 2.0, 1.0, 10**4
ks = range(4, 11)
f = lambda x: lam * x; g = lambda x: mu * x
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in ks])
EX = X0 * np.exp(lam * T)

err = {"naive MC": [], "coupled MC": [], "exact E[Y_N]": []}; se = {"naive MC": [], "coupled MC": []}
for dt in dts:
    N = int(round(T / dt))
    dW = bm.increments(M, N, dt, rng)
    Y = sc.simulate(sc.em_step, X0, dW, dt, f, g)
    XT = X0 * np.exp((lam - mu**2 / 2) * T + mu * dW.sum(axis=1))
    e, s = cv.weak_error(Y, EX); err["naive MC"].append(e); se["naive MC"].append(s)
    e, s = cv.weak_error(Y - XT, 0.0); err["coupled MC"].append(e); se["coupled MC"].append(s)
    err["exact E[Y_N]"].append(abs(X0 * (1 + lam * dt) ** N - EX))

cv.print_table(dts, {**err, "se naive": se["naive MC"], "se coupled": se["coupled MC"]})
cv.convergence_plot(dts, err, ref_orders=(1,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "em_weak_gbm.png"),
                    title=r"EM weak error, GBM $\lambda=2,\ \mu=1$", ylabel=r"$|E[Y_N]-E[X_T]|$")

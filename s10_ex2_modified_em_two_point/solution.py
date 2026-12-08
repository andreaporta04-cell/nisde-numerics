"""
Series 10 - Ex. 2: modified (weak) Euler-Maruyama with discrete increments
    X_{n+1} = X_n + f(X_n) h + g(X_n) xi_n,   P(xi_n = +-sqrt(h)) = 1/2
(E xi = 0, E xi^2 = h, E xi^3 = 0, E xi^4 = h^2 = O(h^2)  -> weak order 1).
f(x) = lam x, g(x) = mu x, lam = 2, mu = 0.1, X0 = 1, T = 1, h = 2^-i, i = 4..10, M = 1e4.
Exact: E[X_T] = X0 e^{lam T};  also E[Y_N] = X0 (1 + lam h)^N exactly (E xi = 0).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, lam, mu, M = 2026, 1.0, 1.0, 2.0, 0.1, 10**4
f = lambda x: lam * x; g = lambda x: mu * x
rng = np.random.default_rng(seed)
dts = np.array([2.0**-i for i in range(4, 11)])
EX = X0 * np.exp(lam * T)
err = {"modified EM (MC)": [], "exact E[Y_N]": []}; se = {"modified EM (MC)": []}
for h in dts:
    N = int(round(T / h))
    xi = bm.two_point((M, N), h, rng)
    Y = sc.simulate(sc.em_step, X0, xi, h, f, g)
    e, s = cv.weak_error(Y, EX); err["modified EM (MC)"].append(e); se["modified EM (MC)"].append(s)
    err["exact E[Y_N]"].append(abs(X0 * (1 + lam * h) ** N - EX))
cv.print_table(dts, {**err, "MC std err": se["modified EM (MC)"]})
cv.convergence_plot(dts, err, ref_orders=(1,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "modified_em_weak.png"),
                    title="Weak EM with two-point increments", ylabel=r"$|E[Y_N]-E[X_T]|$")

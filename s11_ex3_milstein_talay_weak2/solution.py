"""
Series 11 - Ex. 3: weak order 2 schemes for dX = f(X) dt + g(X) dW,
f(x) = lam x + c, g(x) = mu x, lam = 2, mu = 0.1, c = 1, X0 = 1, T = 1, phi(x) = x,
h = 2^-i, i = 1..5, M = 1e4 (here 1e5 to see order 2 more clearly).

Exact:  dE[X] = (lam E[X] + c) dt  ->  E[X_T] = e^{lam T} X0 + c/lam (e^{lam T} - 1).

(3.2) Milstein-Talay with exact iterated integrals:
      I(1,1) = (dW^2 - h)/2,  I(1,0) = h dW/2 + sqrt(h^3/12) eta,  I(0,1) = h dW - I(1,0),  eta ~ N(0,1) indep.
      [ (dW, I(1,0)) jointly Gaussian: Var I(1,0) = h^3/3, Cov(dW, I(1,0)) = h^2/2 ]
(3.3) derivative-free version with chi = sqrt(h) xi, xi in {-sqrt3, 0, sqrt3} w.p. {1/6, 2/3, 1/6}.

For this affine f and linear g both schemes have the same EXACT mean recursion
      E[X_{n+1}] = E[X_n] + (lam E[X_n] + c)(h + lam h^2/2)      (all stochastic terms have zero mean),
which we also plot (clean order 2, no MC noise).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, lam, mu, c, M = 2026, 1.0, 1.0, 2.0, 0.1, 1.0, 10**5
f = lambda x: lam * x + c;  df = lambda x: lam + 0 * x;  d2f = lambda x: 0 * x
g = lambda x: mu * x;       dg = lambda x: mu + 0 * x;   d2g = lambda x: 0 * x
EX = np.exp(lam * T) * X0 + c / lam * (np.exp(lam * T) - 1)
rng = np.random.default_rng(seed)
dts = np.array([2.0**-i for i in range(1, 6)])

err = {"Milstein-Talay (MC)": [], "derivative-free (MC)": [], "exact mean of both": []}
se = {"Milstein-Talay (MC)": [], "derivative-free (MC)": []}
for h in dts:
    N = int(round(T / h))
    X_mt = np.full(M, X0); X_df = np.full(M, X0)
    for n in range(N):
        dW = np.sqrt(h) * rng.standard_normal(M)
        I10 = 0.5 * h * dW + np.sqrt(h**3 / 12) * rng.standard_normal(M)
        I01 = h * dW - I10
        X_mt = sc.milstein_talay_step(X_mt, dW, h, f, g, df, d2f, dg, d2g, I10, I01)
        X_df = sc.weak2_derivative_free_step(X_df, bm.three_point(M, h, rng), h, f, g)
    for lab, X in (("Milstein-Talay (MC)", X_mt), ("derivative-free (MC)", X_df)):
        e, s = cv.weak_error(X, EX); err[lab].append(e); se[lab].append(s)
    m = X0
    for _ in range(N):
        m = m + (lam * m + c) * (h + lam * h**2 / 2)
    err["exact mean of both"].append(abs(m - EX))
cv.print_table(dts, {**err, "se MT": se["Milstein-Talay (MC)"]})
cv.convergence_plot(dts, err, ref_orders=(2,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "milstein_talay_weak2.png"),
                    title="Weak order 2 schemes", ylabel=r"$|E[X_N]-E[X_T]|$")

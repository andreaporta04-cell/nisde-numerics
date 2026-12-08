"""
Series 7 - Ex. 2: dX = -a^2/2 X dt + a sqrt(1 - X^2) dW, exact X_t = sin(a W_t + arcsin X0) (before hitting +-1).
sigma sigma'(x) = a sqrt(1-x^2) * (-a x / sqrt(1-x^2)) = -a^2 x, so Milstein reads
    X_{n+1} = X_n - a^2/2 X_n dt + a sqrt(1-X_n^2) dW - a^2/2 X_n (dW^2 - dt)
Derivative-free: sigma'(X_n) sigma(X_n) ~ (sigma(Z_n) - sigma(X_n)) / sqrt(dt), with
    Z_hat   = X_n + b(X_n) dt + sigma(X_n) sqrt(dt),     Z_tilde = X_n + sigma(X_n) sqrt(dt).
a = 0.5, X0 = 0, T = 0.5, dt = 2^-i T (i = 2..8), M = 1e4.  All strong order 1.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, a, X0, T, M = 2026, 0.5, 0.0, 0.5, 10**4
b = lambda x: -0.5 * a**2 * x
s = lambda x: a * np.sqrt(np.clip(1 - x**2, 0, None))     # clip: protects from |x|>1 round-off
ds = lambda x: -a * x / np.sqrt(np.clip(1 - x**2, 1e-14, None))
rng = np.random.default_rng(seed)
dts = T * np.array([2.0**-i for i in range(2, 9)])
h = dts[-1]; dW = bm.increments(M, int(round(T / h)), h, rng)
XT = np.sin(a * dW.sum(axis=1) + np.arcsin(X0))
err = {"Milstein": [], "DF, Z_hat": [], "DF, Z_tilde": []}
for dt in dts:
    dWc = bm.coarsen(dW, int(round(dt / h)))
    err["Milstein"].append(cv.strong_error(XT, sc.simulate(sc.milstein_step, X0, dWc, dt, b, s, ds)))
    err["DF, Z_hat"].append(cv.strong_error(XT, sc.simulate(sc.milstein_df_step, X0, dWc, dt, b, s, support="hat")))
    err["DF, Z_tilde"].append(cv.strong_error(XT, sc.simulate(sc.milstein_df_step, X0, dWc, dt, b, s, support="tilde")))
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(1,), ylabel=r"$E|X_T-Y_N|$", title="Milstein and derivative-free Milstein",
                    filename=str(pathlib.Path(__file__).parent / "figures" / "milstein_df.png"))

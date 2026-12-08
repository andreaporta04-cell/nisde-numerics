"""
TEMPLATE - WEAK CONVERGENCE STUDY  (copy this file and edit the block "CHANGE HERE")

Recipe:
 1. you need the exact E[phi(X_T)] (closed form, Feynman-Kac, or a very fine reference);
 2. for every dt: simulate M independent paths (Brownian paths need NOT be shared,
    and the increments may be discrete r.v. - two-point for order 1, three-point for order 2);
 3. weak error = |mean(phi(Y_N)) - E[phi(X_T)]|;
 4. ALWAYS compare with the Monte Carlo standard error  sigma/sqrt(M):
    the weak error is visible only while bias >> 2*sigma/sqrt(M).  If the curve flattens,
    increase M or use a variance reduction (coupling with the exact solution / control variate).

Run:  python templates/weak_convergence.py
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

# =========================== CHANGE HERE ===========================
seed = 2026
T, X0 = 1.0, 1.0
lam, mu = 2.0, 0.1                        # GBM  dX = lam X dt + mu X dW
f = lambda x: lam * x
g = lambda x: mu * x
phi = lambda x: x                         # test function
exact_value = X0 * np.exp(lam * T)        # E[phi(X_T)]
ks = range(4, 11)                         # dt = 2^-k
M = 10**5
increments = "gaussian"                   # "gaussian" | "two_point" | "three_point"
# ====================================================================

rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in ks]) * T
err, se = {"EM": []}, {"EM": []}
for dt in dts:
    N = int(round(T / dt))
    if increments == "gaussian":
        dW = bm.increments(M, N, dt, rng)
    elif increments == "two_point":
        dW = bm.two_point((M, N), dt, rng)
    else:
        dW = bm.three_point((M, N), dt, rng)
    Y = sc.simulate(sc.em_step, X0, dW, dt, f, g)
    e, s = cv.weak_error(phi(Y), exact_value)
    err["EM"].append(e); se["EM"].append(s)

cv.print_table(dts, {"weak err": err["EM"], "MC std err": se["EM"]})
cv.convergence_plot(dts, err, ref_orders=(1,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "weak_template.png"),
                    title="Weak error at T", ylabel=r"$|E\varphi(X_T) - E\varphi(Y_N)|$")

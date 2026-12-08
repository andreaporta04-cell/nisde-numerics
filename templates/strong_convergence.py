"""
TEMPLATE - STRONG CONVERGENCE STUDY  (copy this file and edit the block "CHANGE HERE")

Recipe (what the prof always asks):
 1. generate ONE set of Brownian increments on the FINEST grid (dt_ref);
 2. exact solution (or a reference scheme on dt_ref) on that same path;
 3. for every dt: coarsen the increments, run the scheme(s), compute E|X_T - Y_N|;
 4. log-log plot + fitted slope.  Expected: EM 1/2 (1 if additive noise), Milstein 1.

Run:  python templates/strong_convergence.py   -> figure in templates/figures/
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

# =========================== CHANGE HERE ===========================
seed = 2026
T, X0 = 1.0, 1.0
lam, mu = 2.0, 1.0                          # GBM  dX = lam X dt + mu X dW
f = lambda x: lam * x                       # drift
g = lambda x: mu * x                        # diffusion
dg = lambda x: mu + 0 * x                   # g'(x)  (for Milstein)
exact = lambda WT: X0 * np.exp((lam - 0.5 * mu**2) * T + mu * WT)   # None if unknown
ks = range(5, 11)                           # dt = 2^-k
M = 10_000                                  # Monte Carlo paths
k_ref = max(ks)                             # finest grid (use max(ks)+3 if exact is None)
error_kind = "L1"                           # "L1": E|.|   "L2": sqrt(E|.|^2)
# ====================================================================

rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in ks]) * T
N_ref = 2**k_ref
dW_ref = bm.increments(M, N_ref, T / N_ref, rng)

if exact is not None:
    X_T = exact(dW_ref.sum(axis=1))
else:   # reference: Milstein on the finest grid (same Brownian path!)
    X_T = sc.simulate(sc.milstein_step, X0, dW_ref, T / N_ref, f, g, dg)

err = {"Euler-Maruyama": [], "Milstein": []}
for dt in dts:
    dW = bm.coarsen(dW_ref, int(round(dt / (T / N_ref))))
    Y_em = sc.simulate(sc.em_step, X0, dW, dt, f, g)
    Y_mil = sc.simulate(sc.milstein_step, X0, dW, dt, f, g, dg)
    err["Euler-Maruyama"].append(cv.strong_error(X_T, Y_em, error_kind))
    err["Milstein"].append(cv.strong_error(X_T, Y_mil, error_kind))

cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5, 1),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "strong_template.png"),
                    title="Strong error at T", ylabel=r"$E|X_T - Y_N|$")

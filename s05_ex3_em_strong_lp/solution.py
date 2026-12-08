"""
Series 5 - Ex. 3: L^p strong errors of EM, e^{s,p} = (E|Y_N - X_T|^p)^{1/p}, p = 1, 2, 4.
(a) GBM dX = lam X dt + mu X dW (lam = 2, mu = 1): e <= C_p dt^{1/2}
(b) OU  dX = -lam X dt + mu dW (additive noise):   e <= C_p dt
M = 1e5 paths with delta t = 2^-10, EM with Dt = 2^l delta t (l = 1..5), same paths.
The constant C_p is estimated as e / dt^q (q = 1/2 or 1) on the finest grid.
For OU the exact X_T on the same path: X_T = e^{-lam T} X0 + mu sum_k e^{-lam (T - s)} dW over fine grid
(we use the exact one-step OU recursion on the fine grid with the joint (dW, J) increments).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, convergence as cv

rng = np.random.default_rng(2026)
T, X0, lam, mu, M = 1.0, 1.0, 2.0, 1.0, 10**5
h = 2.0**-10; Nf = int(T / h); ls = np.arange(1, 6); dts = h * 2.0**ls
out = pathlib.Path(__file__).parent / "figures"

# (a) GBM -------------------------------------------------------------------------
dW = bm.increments(M, Nf, h, rng)
XT = X0 * np.exp((lam - mu**2 / 2) * T + mu * dW.sum(1))
errA = {f"p={p}": [] for p in (1, 2, 4)}
for dt in dts:
    Y = X0 * np.prod(1 + lam * dt + mu * bm.coarsen(dW, int(dt / h)), axis=1)
    for p in (1, 2, 4):
        errA[f"p={p}"].append(np.mean(np.abs(Y - XT) ** p) ** (1 / p))
print("GBM:"); cv.print_table(dts, errA)
print("  C_p ~ e/dt^0.5 :", {k: round(v[0] / dts[0] ** .5, 2) for k, v in errA.items()})
cv.convergence_plot(dts, errA, ref_orders=(0.5,), filename=str(out / "gbm_lp.png"),
                    title="EM, GBM: $L^p$ strong error", ylabel=r"$(E|Y_N-X_T|^p)^{1/p}$")

# (b) OU, additive noise: exact solution on the same path via joint (dW, J) on the fine grid
dW, J = bm.ou_increments(h, M, Nf, rng, a=lam)
XT = np.full(M, X0)
for n in range(Nf):
    XT = np.exp(-lam * h) * XT + mu * J[:, n]
errB = {f"p={p}": [] for p in (1, 2, 4)}
for dt in dts:
    dWc = bm.coarsen(dW, int(dt / h)); Y = np.full(M, X0)
    for n in range(dWc.shape[1]):
        Y = Y - lam * Y * dt + mu * dWc[:, n]
    for p in (1, 2, 4):
        errB[f"p={p}"].append(np.mean(np.abs(Y - XT) ** p) ** (1 / p))
print("OU (additive noise):"); cv.print_table(dts, errB)
print("  C_p ~ e/dt :", {k: round(v[0] / dts[0], 2) for k, v in errB.items()})
cv.convergence_plot(dts, errB, ref_orders=(1,), filename=str(out / "ou_lp.png"),
                    title="EM, OU (additive noise): $L^p$ strong error", ylabel=r"$(E|Y_N-X_T|^p)^{1/p}$")

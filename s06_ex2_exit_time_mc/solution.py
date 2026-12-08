"""
Series 6 - Ex. 2 (Monte Carlo check of the Feynman-Kac answers):
 2) B Brownian motion, tau = exit time from (-1, 1) starting at x:  u(x) = E[tau] solves u''/2 = -1, u(+-1) = 0
    -> u(x) = 1 - x^2, E[tau | x = 0] = 1.
 3) dX = sigma(X) dB on (0, 1): P(X_tau = 1) = x for ANY sigma > 0 (u'' = 0 with u(0)=0, u(1)=1).
Simulation with EM and a discrete exit check -> the exit is detected late (overshoot):
the bias of a discretely monitored exit time is O(sqrt(dt)), not O(dt)!
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import convergence as cv

rng = np.random.default_rng(2026)
M = 20000

def exit_time(x0, sigma, a, b, dt, tmax=50.0):
    X = np.full(M, x0); tau = np.full(M, np.nan); alive = np.ones(M, bool); t = 0.0
    while alive.any() and t < tmax:
        idx = np.flatnonzero(alive)
        X[idx] += sigma(X[idx]) * np.sqrt(dt) * rng.standard_normal(idx.size)
        t += dt
        out = idx[(X[idx] <= a) | (X[idx] >= b)]
        tau[out] = t; alive[out] = False
    return tau, X

print("2) E[tau] for BM in (-1,1), x = 0 (exact 1):")
dts = 2.0 ** -np.arange(4, 11); err = []
for dt in dts:
    tau, _ = exit_time(0.0, lambda x: np.ones_like(x), -1.0, 1.0, dt)
    err.append(abs(np.nanmean(tau) - 1)); print(f"   dt = {dt:.2e}: E[tau] ~ {np.nanmean(tau):.4f}")
cv.convergence_plot(dts, {"|E[tau_dt] - 1|": err}, ref_orders=(0.5, 1),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "exit_time_bias.png"),
                    title="Discretely monitored exit time: bias", ylabel="error")
for x in (-0.5, 0.5):
    tau, _ = exit_time(x, lambda y: np.ones_like(y), -1.0, 1.0, 2.0**-10)
    print(f"   x = {x}: E[tau] ~ {np.nanmean(tau):.4f}   (exact 1 - x^2 = {1 - x*x:.4f})")

print("3) P(X_tau = 1) for dX = sigma(X) dB on (0,1), sigma(x) = 1 + x^2 (exact = x):")
for x in (0.2, 0.5, 0.8):
    _, X = exit_time(x, lambda y: 1 + y**2, 0.0, 1.0, 2.0**-12)
    print(f"   x = {x}: P ~ {np.mean(X >= 1):.4f}")

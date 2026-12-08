"""
Series 2 - Ex. 5: Brownian bridge.  Z(t) = B(t) - t/T B(T) has Cov = min(s,t) - st/T.
Process pinned at X(0) = x, X(T) = y:
    X(t) = x + B(t) - (t/T)(x + B(T) - y)  =  x - t/T (x - y) + Z(t)
    E[X(t)] = x - t/T (x - y),  Cov = min(s,t) - st/T.
Simulate on [0, 2], x = 1, y = 2, dt = 2^-4, 2^-6, 2^-8, M = 20, 200, 2000: empirical mean vs exact.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import brownian as bm

rng = np.random.default_rng(2026)
T, x, y = 2.0, 1.0, 2.0
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
fig, axs = plt.subplots(3, 3, figsize=(13, 10), sharey=True)
for i, k in enumerate((4, 6, 8)):
    dt = 2.0**-k; N = int(round(T / dt)); t = np.linspace(0, T, N + 1)
    for j, M in enumerate((20, 200, 2000)):
        B = bm.paths(bm.increments(M, N, dt, rng))
        X = x + B - (t / T) * (x + B[:, -1:] - y)
        ax = axs[i, j]
        ax.plot(t, X[:min(M, 50)].T, color="0.75", lw=0.5)
        ax.plot(t, X.mean(axis=0), "r", lw=2, label="empirical mean")
        ax.plot(t, x - t / T * (x - y), "g--", lw=2, label="exact mean")
        ax.set_title(rf"$\Delta t=2^{{-{k}}}$, M={M}", fontsize=10)
        if i == 0 and j == 0: ax.legend(fontsize=8)
        # check the variance at t = T/2: exact T/2 - (T/2)^2/T = T/4
        if j == 2:
            print(f"dt=2^-{k}, M={M}: Var X(T/2) = {X[:, N // 2].var():.4f} (exact {T/4:.4f}), "
                  f"max |mean - exact| = {np.max(np.abs(X.mean(0) - (x - t/T*(x-y)))):.4f}")
fig.tight_layout(); fig.savefig(out / "brownian_bridge.png", dpi=120)

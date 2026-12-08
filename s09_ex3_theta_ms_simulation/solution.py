"""
Series 9 - Ex. 3: simulate E[X_n^2] for the stochastic theta-method,
dX = lam X dt + mu X dW,  T=500, X0=1, lam=-1.1, mu=1, dt=2, theta = 0, 1/2, 1.

The exact SDE is mean-square stable (2 lam + mu^2 = -1.2 < 0).
theta=0 needs h < 0.99 -> UNSTABLE with h = 2;  theta = 1/2, 1 are stable for any h.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import schemes as sc

seed, T, X0, lam, mu, h, M = 2026, 500.0, 1.0, -1.1, 1.0, 2.0, 100   # M=100 as in the prof's code
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
rng = np.random.default_rng(seed)
N = int(round(T / h)); t = h * np.arange(N + 1)
p, q2 = h * lam, h * mu**2

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.semilogy(t, X0**2 * np.exp((2 * lam + mu**2) * t), "k", lw=2, label="exact $E[X(t)^2]$")
for th in (0.0, 0.5, 1.0):
    r = ((1 + (1 - th) * p) ** 2 + q2) / (1 - th * p) ** 2
    X = np.full(M, X0); m2 = [X0**2]
    for n in range(N):     # same Brownian increments for the 3 schemes is not needed here
        X = sc.theta_linear_step(X, np.sqrt(h) * rng.standard_normal(M), h, lam, mu, th)
        m2.append(np.mean(X**2))
    l, = ax.semilogy(t, m2, lw=1.5, label=rf"$\theta={th:g}$, MC ($r_\theta$={r:.3f})")
    ax.semilogy(t, X0**2 * r ** np.arange(N + 1), "--", color=l.get_color(), lw=1,
                label=rf"$\theta={th:g}$, exact $r_\theta^n$")
    print(f"theta={th}: r_theta = {r:.4f}  ->  {'stable' if r < 1 else 'UNSTABLE'};  "
          f"MC E[X_N^2] = {m2[-1]:.3e}   exact r^N = {r**N:.3e}")
ax.set_xlabel("t"); ax.set_ylabel(r"$E[X_n^2]$"); ax.grid(alpha=.3); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(out / "ms_theta_dt2.png", dpi=150)

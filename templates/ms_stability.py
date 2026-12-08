"""
TEMPLATE - MEAN-SQUARE STABILITY of the stochastic theta-method (Lecture 11, Series 9)

Test equation  dX = lam X dt + mu X dW.
  exact:   E[X_t^2] = X0^2 exp((2 lam + mu^2) t)  -> 0  iff  2 lam + mu^2 < 0
  theta:   X_{n+1} = (1 + (1-theta) p + q xi) / (1 - theta p) X_n,  p = h lam, q = sqrt(h) mu, xi~N(0,1)
           E[X_{n+1}^2] = R(p,q) E[X_n^2],   R = ((1 + (1-theta) p)^2 + q^2) / (1 - theta p)^2
           mean-square stable  iff  R < 1.

This script does BOTH: (a) Monte Carlo E[X_n^2] in time, (b) plot of the stability domains.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import schemes as sc

# =========================== CHANGE HERE ===========================
seed = 2026
T, X0, lam, mu, h = 500.0, 1.0, -1.1, 1.0, 2.0
thetas = (0.0, 0.5, 1.0)
M = 10_000
# ====================================================================
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
rng = np.random.default_rng(seed)
N = int(round(T / h)); t = h * np.arange(N + 1)
p, q2 = h * lam, h * mu**2

fig, ax = plt.subplots()
ax.semilogy(t, X0**2 * np.exp((2 * lam + mu**2) * t), "k", lw=2, label="exact")
for th in thetas:
    R = ((1 + (1 - th) * p) ** 2 + q2) / (1 - th * p) ** 2
    X = np.full(M, X0); m2 = [X0**2]
    for n in range(N):
        X = sc.theta_linear_step(X, np.sqrt(h) * rng.standard_normal(M), h, lam, mu, th)
        m2.append(np.mean(X**2))
    ax.semilogy(t, m2, label=rf"$\theta={th}$ MC   (R={R:.3f})")
    ax.semilogy(t, X0**2 * R ** np.arange(N + 1), "--", lw=1, label=rf"$\theta={th}$ exact $R^n$")
    print(f"theta={th}: R = {R:.4f} -> {'stable' if R < 1 else 'UNSTABLE'}")
ax.set_xlabel("t"); ax.set_ylabel(r"$E[X_n^2]$"); ax.legend(fontsize=8); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(out / "ms_stability_time.png", dpi=150); plt.close(fig)

# --- stability domains in the plane x = h lam, y = h mu^2
x = np.linspace(-6, 2, 801); y = np.linspace(0, 8, 801); Xg, Yg = np.meshgrid(x, y)
fig, axs = plt.subplots(1, len(thetas), figsize=(4.2 * len(thetas), 4))
for ax, th in zip(np.atleast_1d(axs), thetas):
    with np.errstate(divide="ignore", invalid="ignore"):
        R = ((1 + (1 - th) * Xg) ** 2 + Yg) / (1 - th * Xg) ** 2
    ax.contourf(Xg, Yg, (R < 1).astype(float), levels=[0.5, 1.5], colors=["tab:blue"], alpha=.4)
    ax.plot(x, -2 * x, "k--", label=r"exact: $y=-2x$")
    ax.set_xlim(x[0], x[-1]); ax.set_ylim(y[0], y[-1])
    ax.set_title(rf"$\theta={th}$"); ax.set_xlabel(r"$h\lambda$"); ax.set_ylabel(r"$h\mu^2$")
    ax.legend(loc="upper right", fontsize=8)
fig.tight_layout(); fig.savefig(out / "ms_stability_domains.png", dpi=150); plt.close(fig)

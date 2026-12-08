"""
Series 4 - Ex. 6: GBM dX = lam X dt + mu X dW, lam = 2, mu = 1, X0 = 1.
1) exact: X_t = X0 exp((lam - mu^2/2) t + mu W_t)   (Ito on log X).
2) one Brownian path on [0,1] with delta t = 2^-8; EM with Dt = 2^4 dt and 2^2 dt on the SAME path.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(2022)
lam, mu, X0, T = 2.0, 1.0, 1.0, 1.0
dt = 2.0**-8; N = int(T / dt); t = np.linspace(0, T, N + 1)
dW = np.sqrt(dt) * rng.standard_normal(N); W = np.concatenate([[0], np.cumsum(dW)])
X = X0 * np.exp((lam - mu**2 / 2) * t + mu * W)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(t, X, "k", lw=2, label="exact")
for R in (2**4, 2**2):
    Dt = R * dt; dWc = W[R::R] - W[:-R:R]
    Y = X0 * np.concatenate([[1], np.cumprod(1 + lam * Dt + mu * dWc)])
    ax.plot(t[::R], Y, "o-", ms=3, label=rf"EM, $\Delta t = {R}\,\delta t$")
    print(f"Dt = {Dt:.4f}: |X_T - Y_N| = {abs(X[-1] - Y[-1]):.4f}")
ax.set_xlabel("t"); ax.set_ylabel("X"); ax.legend(); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(pathlib.Path(__file__).parent / "figures" / "gbm_em_paths.png", dpi=150)

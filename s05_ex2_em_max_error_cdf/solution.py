"""
Series 5 - Ex. 2: GBM, X0 = 1, mu = 2, sigma = 1, T = 1, EM.
1) ONE realisation: max_n |X(t_n) - Y_n| vs sqrt(dt) for dt = 0.1, 0.05, 0.01, 0.005, 0.001 (same path).
2) Z_N = max_n |X(t_n) - Y_n| / sqrt(dt), N = 100 and 1000, M = 1000: empirical CDFs nearly coincide
   -> Z_N converges in law: the error is EXACTLY of size sqrt(dt) (strong order 1/2 is sharp).
3) Z^alpha_N = max|.|/dt^alpha with alpha < 1/2 = Z_N dt^{1/2-alpha} -> 0: the CDF moves to a step at 0.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
mu, sig, X0, T = 2.0, 1.0, 1.0, 1.0

def max_err(dW, dt):
    t = dt * np.arange(1, dW.shape[1] + 1)
    X = X0 * np.exp((mu - sig**2 / 2) * t + sig * np.cumsum(dW, 1))
    Y = X0 * np.cumprod(1 + mu * dt + sig * dW, 1)
    return np.max(np.abs(X - Y), axis=1)

# 1) one path, finest grid dt = 0.001 (1000 steps), coarser grids are multiples
dW = np.sqrt(1e-3) * rng.standard_normal((1, 1000))
dts = [0.1, 0.05, 0.01, 0.005, 0.001]; e = []
for dt in dts:
    r = int(round(dt / 1e-3)); e.append(max_err(dW.reshape(1, -1, r).sum(2), dt)[0])
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(np.sqrt(dts), e, "o-"); ax.set_xlabel(r"$\sqrt{\Delta t}$"); ax.set_ylabel(r"$\max_n|X_{t_n}-Y_n|$")
ax.set_title("one realisation"); ax.grid(alpha=.3); fig.tight_layout(); fig.savefig(out / "single_path.png", dpi=130); plt.close(fig)

# 2) and 3)
M = 1000
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
for N in (100, 1000):
    dt = T / N; me = max_err(np.sqrt(dt) * rng.standard_normal((M, N)), dt)
    for ax, alpha in zip(axs, (0.5, 0.25)):
        Z = np.sort(me / dt**alpha)
        ax.step(Z, np.arange(1, M + 1) / M, where="post", label=f"N = {N}")
        ax.set_title(rf"empirical CDF of $Z_N^\alpha$, $\alpha={alpha}$"); ax.set_xlim(0, np.quantile(Z, .98) * 1.5)
    print(f"N={N}: median Z_N (alpha=1/2) = {np.median(me/np.sqrt(dt)):.3f},  median Z^(1/4)_N = {np.median(me/dt**0.25):.3f}")
for ax in axs: ax.legend(); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(out / "cdf_ZN.png", dpi=130)

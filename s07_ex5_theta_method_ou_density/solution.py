"""
Series 7 - Ex. 5: theta-method for the OU/Langevin equation dX = -b X dt + sigma dW,
sigma = sqrt(2/eps), b = 1/eps  ->  stationary law N(0, sigma^2/(2b)) = N(0, 1).
    X_{n+1} = [(1 - (1-theta) b h) X_n + sigma dW_n] / (1 + theta b h)
iii) paths for eps = 1/20, N = 2^k (k = 2,4,6): theta = 0 blows up when h > 2/b = 0.1.
iv)  histograms of X_N (N = 2^6, M = 1e4) for eps = 1/20, 1/40, 1/60.
v)   for fixed h the chain has stationary variance
        v_inf = sigma^2 h / ((1+theta b h)^2 - (1-(1-theta) b h)^2) = sigma^2 / (b (2 + (2 theta - 1) b h))
     = sigma^2/(2b) for EVERY h  iff  theta = 1/2.  Converges iff |1-(1-theta)bh| < 1+theta bh,
     i.e. no constraint for theta >= 1/2, h < 2/((1-2 theta) b) for theta < 1/2.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
rng = np.random.default_rng(2026)
thetas, X0, T, M = (0.0, 0.5, 1.0), 1.0, 1.0, 10**4

def step(X, dW, h, b, sig, th):
    return ((1 - (1 - th) * b * h) * X + sig * dW) / (1 + th * b * h)

eps = 1 / 20; b, sig = 1 / eps, np.sqrt(2 / eps)
fig, axs = plt.subplots(3, 3, figsize=(12, 9))
for i, th in enumerate(thetas):
    for j, k in enumerate((2, 4, 6)):
        N = 2**k; h = T / N; X = [X0]
        for n in range(N):
            X.append(step(X[-1], np.sqrt(h) * rng.standard_normal(), h, b, sig, th))
        axs[i, j].plot(np.linspace(0, T, N + 1), X, lw=1.5)
        axs[i, j].set_title(rf"$\theta={th:g}$, $h=2^{{-{k}}}$, $bh={b*h:.2f}$", fontsize=10)
fig.tight_layout(); fig.savefig(out / "theta_paths.png", dpi=130); plt.close(fig)

N = 2**6; h = T / N; xs = np.linspace(-4, 4, 400)
fig, axs = plt.subplots(3, 3, figsize=(12, 9))
for i, th in enumerate(thetas):
    for j, eps in enumerate((1 / 20, 1 / 40, 1 / 60)):
        b, sig = 1 / eps, np.sqrt(2 / eps)
        X = np.full(M, X0)
        for n in range(N):
            X = step(X, np.sqrt(h) * rng.standard_normal(M), h, b, sig, th)
        v_inf = sig**2 / (b * (2 + (2 * th - 1) * b * h)) if abs(1 - (1 - th) * b * h) < 1 + th * b * h else np.inf
        ax = axs[i, j]
        if np.all(np.isfinite(X)) and np.std(X) < 50:
            ax.hist(X, bins=60, density=True, alpha=.6, label="histogram $X_N$")
        else:
            ax.text(0.5, 0.5, f"diverged\nstd = {np.std(X):.1e}", transform=ax.transAxes, ha="center")
        ax.plot(xs, np.exp(-xs**2 / 2) / np.sqrt(2 * np.pi), "k", label=r"$N(0,1)$ exact")
        if np.isfinite(v_inf):
            ax.plot(xs, np.exp(-xs**2 / (2 * v_inf)) / np.sqrt(2 * np.pi * v_inf), "r--", label=rf"$N(0,{v_inf:.2f})$")
        ax.set_xlim(-4, 4); ax.set_title(rf"$\theta={th:g}$, $\varepsilon=1/{round(1/eps)}$, $bh={b*h:.2f}$", fontsize=10)
        ax.legend(fontsize=7)
        print(f"theta={th}, eps=1/{round(1/eps)}: bh={b*h:.3f}, sample var={np.var(X):.3e}, predicted v_inf={v_inf:.3f}")
fig.tight_layout(); fig.savefig(out / "theta_densities.png", dpi=130); plt.close(fig)

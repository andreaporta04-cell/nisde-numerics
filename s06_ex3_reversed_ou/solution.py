"""
Series 6 - Ex. 3 (numerical illustration): time reversal of the OU process (the idea behind diffusion models).
Forward  dX = -X dt + sigma dB,  X_0 = x0  ->  X_t ~ N(e^{-t} x0, alpha_t),  alpha_t = sigma^2/2 (1 - e^{-2t}).
Reversed process with rho(x, t) = rho(x, T - t | x0, 0):
    dXbar = [ Xbar + sigma^2 grad log rho(Xbar, T - t) ] dt + sigma dB,   Xbar_0 ~ N(e^{-T} x0, alpha_T),
    grad log rho(x, s) = -(x - e^{-s} x0) / alpha_s        (the "score").
Check: the histograms of Xbar_t match N(e^{-(T-t)} x0, alpha_{T-t}); at t -> T the law concentrates at x0.
(alpha_s -> 0 as s -> 0: the score blows up, so we stop at T - eps.)
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
x0, sig, T, M, dt, eps = 2.0, 1.0, 2.0, 50000, 1e-3, 1e-2
alpha = lambda s: sig**2 / 2 * (1 - np.exp(-2 * s))
score = lambda x, s: -(x - np.exp(-s) * x0) / alpha(s)
X = np.exp(-T) * x0 + np.sqrt(alpha(T)) * rng.standard_normal(M)
snap_times = [0.0, 1.0, 1.5, 1.9, T - eps]; snaps = {0.0: X.copy()}
t = 0.0
while t < T - eps - 1e-12:
    s = T - t
    X = X + (X + sig**2 * score(X, s)) * dt + sig * np.sqrt(dt) * rng.standard_normal(M)
    t += dt
    for ts in snap_times:
        if ts not in snaps and t >= ts - 1e-9:
            snaps[ts] = X.copy()
fig, axs = plt.subplots(1, len(snap_times), figsize=(18, 3.5))
for ax, ts in zip(axs, snap_times):
    s = T - ts; m, v = np.exp(-s) * x0, alpha(s)
    Y = snaps[ts]; xs = np.linspace(m - 4 * np.sqrt(v), m + 4 * np.sqrt(v), 300)
    ax.hist(Y, bins=80, density=True, alpha=.6)
    ax.plot(xs, np.exp(-(xs - m) ** 2 / (2 * v)) / np.sqrt(2 * np.pi * v), "k")
    ax.set_title(rf"$t={ts:.2f}$: mean {Y.mean():.3f} (ex. {m:.3f})", fontsize=9)
    print(f"t = {ts:.2f}: sample mean {Y.mean():.4f} (exact {m:.4f}), var {Y.var():.4f} (exact {v:.4f})")
fig.tight_layout(); fig.savefig(pathlib.Path(__file__).parent / "figures" / "reversed_ou.png", dpi=120)

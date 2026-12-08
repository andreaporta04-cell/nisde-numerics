"""
Series 2 - Ex. 6: refining a Brownian path (Brownian bridge interpolation).
Given W(t_i), W(t_{i+1}) with t_{i+1} - t_i = h, the value at t_i + alpha h is
    W(t_i + alpha h) = (1 - alpha) W(t_i) + alpha W(t_{i+1}) + Y,   Y ~ N(0, alpha (1 - alpha) h)
independent of everything else  (alpha = 1/2: N(0, h/4)).
W on [0, 4] with 101 points (h = 0.04), refined to 201 points for alpha = 1/4, 1/2, 3/4.
Check: increments of the refined path have the right variances (alpha h and (1-alpha) h).
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
T, N = 4.0, 100; h = T / N; t = np.linspace(0, T, N + 1)
W = np.concatenate([[0], np.cumsum(np.sqrt(h) * rng.standard_normal(N))])

def refine(W, t, alpha, rng):
    h = t[1] - t[0]
    Wm = (1 - alpha) * W[:-1] + alpha * W[1:] + np.sqrt(alpha * (1 - alpha) * h) * rng.standard_normal(len(W) - 1)
    tr = np.empty(2 * len(W) - 1); Wr = np.empty_like(tr)
    tr[0::2], Wr[0::2] = t, W
    tr[1::2], Wr[1::2] = t[:-1] + alpha * h, Wm
    return tr, Wr

fig, axs = plt.subplots(1, 3, figsize=(15, 4))
for ax, a in zip(axs, (0.25, 0.5, 0.75)):
    tr, Wr = refine(W, t, a, rng)
    ax.plot(tr, Wr, "r-", lw=0.8, label="refined (201 pts)")
    ax.plot(t, W, "k.", ms=4, label="original (101 pts)")
    ax.set_title(rf"$\alpha={a}$"); ax.set_xlabel("t"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(out / "refinement.png", dpi=130)

# statistical check over many paths
M = 20000; Ws = np.concatenate([np.zeros((M, 1)), np.cumsum(np.sqrt(h) * rng.standard_normal((M, N)), 1)], 1)
for a in (0.25, 0.5, 0.75):
    Wm = (1 - a) * Ws[:, :-1] + a * Ws[:, 1:] + np.sqrt(a * (1 - a) * h) * rng.standard_normal((M, N))
    v1, v2 = np.var(Wm - Ws[:, :-1]), np.var(Ws[:, 1:] - Wm)
    c = np.mean((Wm - Ws[:, :-1]) * (Ws[:, 1:] - Wm))
    print(f"alpha={a}: Var first piece {v1:.5f} (exact {a*h:.5f}), second {v2:.5f} (exact {(1-a)*h:.5f}), Cov {c:+.1e} (exact 0)")

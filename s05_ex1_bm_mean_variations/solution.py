"""
Series 5 - Ex. 1: i) simulate BM on [0,1] with dt = 2^-4, 2^-6, 2^-8; empirical mean over 20, 200, 2000 paths -> 0.
ii) quadratic variation V2 = sum |dB|^2 -> t (a.s.),  first variation V1 = sum |dB| -> infinity
    (E[V1] = m sqrt(dt) sqrt(2/pi) = t sqrt(2/(pi dt))).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import brownian as bm

rng = np.random.default_rng(2026)
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
fig, axs = plt.subplots(3, 3, figsize=(13, 10), sharey=True)
for i, k in enumerate((4, 6, 8)):
    dt = 2.0**-k; N = 2**k; t = np.linspace(0, 1, N + 1)
    for j, M in enumerate((20, 200, 2000)):
        B = bm.paths(bm.increments(M, N, dt, rng))
        axs[i, j].plot(t, B[:min(M, 50)].T, color="0.75", lw=.5)
        axs[i, j].plot(t, B.mean(0), "r", lw=2, label="mean"); axs[i, j].axhline(0, color="g", ls="--")
        axs[i, j].set_title(rf"$\Delta t=2^{{-{k}}}$, M={M}  (max|mean|={np.abs(B.mean(0)).max():.2f})", fontsize=9)
fig.tight_layout(); fig.savefig(out / "bm_mean.png", dpi=120); plt.close(fig)

# ii) variations of ONE path, refined on finer and finer grids (same path!)
K = 20; dW = bm.increments(1, 2**K, 2.0**-K, rng)
ks = np.arange(2, K + 1); V1, V2 = [], []
for k in ks:
    d = bm.coarsen(dW, 2 ** (K - k))
    V1.append(np.abs(d).sum()); V2.append((d**2).sum())
    if k % 4 == 0:
        print(f"dt=2^-{k:2d}: V1 = {V1[-1]:9.2f}  (E = {np.sqrt(2/np.pi)*2**(k/2):9.2f}),  V2 = {V2[-1]:.4f}  (-> t = 1)")
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].loglog(2.0**-ks, V1, "o-", label=r"$V^1$"); ax[0].loglog(2.0**-ks, np.sqrt(2 / np.pi) * 2.0**(ks / 2), "k--", label=r"$\sqrt{2/(\pi\Delta t)}$")
ax[0].set_xlabel(r"$\Delta t$"); ax[0].legend(); ax[0].set_title("first variation diverges")
ax[1].semilogx(2.0**-ks, V2, "o-", label=r"$V^2$"); ax[1].axhline(1, color="k", ls="--", label="t = 1")
ax[1].set_xlabel(r"$\Delta t$"); ax[1].legend(); ax[1].set_title("quadratic variation -> t")
fig.tight_layout(); fig.savefig(out / "variations.png", dpi=130)

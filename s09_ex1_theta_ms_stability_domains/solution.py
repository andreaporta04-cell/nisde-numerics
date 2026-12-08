"""
Series 9 - Ex. 1: mean-square stability domain S_theta of the stochastic theta-method
applied to dX = lam X dt + mu X dW, plotted in the plane x = h lam, y = h mu^2.

    E[X_{n+1}^2] = r_theta E[X_n^2],  r_theta = ((1 + (1-theta) p)^2 + q^2) / (1 - theta p)^2
    r_theta < 1  <=>  2p + (1 - 2 theta) p^2 + q^2 < 0          (p = h lam, q^2 = h mu^2)
    exact SDE:  S = {2 lam + mu^2 < 0}  i.e.  y < -2x
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
x = np.linspace(-4, 4, 1201); y = np.linspace(0, 8, 1201); X, Y = np.meshgrid(x, y)

regions = {"S (exact SDE)": 2 * X + Y < 0}
for th in (0.0, 0.5, 1.0):
    regions[rf"$S_{{{th:g}}}$"] = 2 * X + (1 - 2 * th) * X**2 + Y < 0

fig, axs = plt.subplots(1, 4, figsize=(16, 3.8))
for ax, (lab, R) in zip(axs, regions.items()):
    ax.contourf(X, Y, R.astype(float), levels=[0.5, 1.5], colors=["tab:blue"], alpha=.45)
    ax.plot(x, -2 * x, "k--", lw=1, label="boundary of S")
    ax.set_title(lab); ax.set_xlabel(r"$h\lambda$"); ax.set_ylabel(r"$h\mu^2$")
    ax.set_ylim(0, 8); ax.legend(fontsize=8, loc="upper right")
fig.tight_layout(); fig.savefig(out / "stability_domains.png", dpi=150)

# ii) step-size restriction for theta < 1/2 (example values of Series 9 Ex. 3)
lam, mu = -1.1, 1.0
for th in (0.0, 0.25, 0.5, 1.0):
    if th < 0.5:
        hmax = -(2 * lam + mu**2) / ((1 - 2 * th) * lam**2)
        print(f"theta={th}: mean-square stable iff h < {hmax:.4f}")
    else:
        print(f"theta={th}: mean-square stable for every h (A-stable in mean square)")

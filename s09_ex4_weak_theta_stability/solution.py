"""
Series 9 - Ex. 4: simplified WEAK theta-scheme with two-point increments
    Y_{n+1} = Y_n + theta mu Y_{n+1} dt + (1-theta) mu Y_n dt + sigma Y_n dW_hat,  dW_hat = +-sqrt(dt)
          = (a + b V_n) Y_n,   a = (1+(1-theta) mu dt)/(1-theta mu dt),  b = sigma sqrt(dt)/(1-theta mu dt),
            V_n = +-1 w.p. 1/2.
 mean-square stable   <=>  a^2 + b^2 < 1        (same as the Gaussian theta-method)
 asymptotically stable <=> E log|a + b V| = 1/2 log|a^2 - b^2| < 0  <=>  |a^2 - b^2| < 1
Plot of both regions in the plane (x, y) = (dt mu, dt sigma^2).
Check by simulation: (1/n) log|Y_n| -> 1/2 log|a^2-b^2| (law of large numbers).
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
x = np.linspace(-6, 2, 1201); y = np.linspace(0, 8, 1201); X, Yg = np.meshgrid(x, y)

fig, axs = plt.subplots(1, 3, figsize=(13, 4))
for ax, th in zip(axs, (0.0, 0.5, 1.0)):
    with np.errstate(divide="ignore", invalid="ignore"):
        a = (1 + (1 - th) * X) / (1 - th * X)
        b2 = Yg / (1 - th * X) ** 2
        ms = (a**2 + b2 < 1).astype(float)
        asym = (np.abs(a**2 - b2) < 1).astype(float)
    ax.contourf(X, Yg, asym, levels=[0.5, 1.5], colors=["tab:orange"], alpha=.35)
    ax.contourf(X, Yg, ms, levels=[0.5, 1.5], colors=["tab:blue"], alpha=.45)
    ax.plot([], [], "s", color="tab:orange", alpha=.5, label="asymptotic (a.s.)")
    ax.plot([], [], "s", color="tab:blue", alpha=.6, label="mean square")
    ax.set_title(rf"weak $\theta$-scheme, $\theta={th:g}$")
    ax.set_xlabel(r"$\Delta t\,\mu$"); ax.set_ylabel(r"$\Delta t\,\sigma^2$"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(out / "weak_theta_stability.png", dpi=150)

# numerical check of the a.s. growth rate
rng = np.random.default_rng(2026)
mu, sig, dt, n, th = -0.4, 1.0, 0.5, 20000, 0.0   # MS unstable but a.s. stable
a = (1 + (1 - th) * mu * dt) / (1 - th * mu * dt); b = sig * np.sqrt(dt) / (1 - th * mu * dt)
V = 2 * rng.integers(0, 2, size=n) - 1
rate_mc = np.mean(np.log(np.abs(a + b * V)))
print(f"theta={th}, mu dt={mu*dt}, sigma^2 dt={sig**2*dt}:  a^2+b^2 = {a*a+b*b:.3f} (MS {'stable' if a*a+b*b<1 else 'unstable'}),"
      f"  1/2 log|a^2-b^2| = {0.5*np.log(abs(a*a-b*b)):.4f},  MC (1/n)log|Y_n| = {rate_mc:.4f}")

"""
Series 8 - Ex. 2: divergence of Euler-Maruyama for a superlinear drift (Hutzenthaler-Jentzen-Kloeden).
    dX = -10 sgn(X) |X|^1.1 dt + 4 dW on [0, 10], X0 = 0.
    EM: Y_{n+1} = Y_n - 10 sgn(Y_n) |Y_n|^1.1 dt + 4 dW_n,  dt = 10/N, N = 1..53, M = 1e4.
Mechanism: if once |Y_n| is large enough that dt*10|Y_n|^0.1 > 2, the step OVERSHOOTS:
|Y_{n+1}| ~ 10 dt |Y_n|^1.1 >> |Y_n| -> double-exponential blow-up.  The probability of the
triggering event is tiny (Gaussian tail) but the size is doubly exponential, so E|Y_N| = +inf in the limit.
"""
import pathlib, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
T, M = 10.0, 10**4
Ns = np.arange(1, 54); means = []
with np.errstate(over="ignore", invalid="ignore"):
    for N in Ns:
        dt = T / N; Y = np.zeros(M)
        for n in range(N):
            Y = Y - 10 * np.sign(Y) * np.abs(Y) ** 1.1 * dt + 4 * np.sqrt(dt) * rng.standard_normal(M)
        m = np.mean(np.abs(Y))
        means.append(m if np.isfinite(m) else np.inf)
means = np.array(means)
for N, m in zip(Ns, means):
    if N <= 5 or N >= 48 or N % 10 == 0:
        print(f"N = {N:3d}  dt = {T/N:6.3f}   E|Y_N| ~ {m:.3e}")
fin = np.isfinite(means)
# values reach 1e303: matplotlib's log axis overflows, so we plot log10 E|Y_N| on a linear axis
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(Ns[fin], np.log10(means[fin]), "o-", ms=3, label=r"$\log_{10}$ of MC estimate of $E|Y_N|$")
if (~fin).any():
    ax.plot(Ns[~fin], np.full((~fin).sum(), 308), "rx", ms=8, label="overflow (inf/NaN)")
ax.set_xlabel("N  (dt = 10/N)"); ax.set_ylabel(r"$\log_{10} E|Y_N|$"); ax.grid(alpha=.3); ax.legend()
fig.tight_layout(); fig.savefig(pathlib.Path(__file__).parent / "figures" / "em_divergence.png", dpi=150)

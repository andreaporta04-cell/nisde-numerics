"""
Series 3 - Ex. 2 (numerical illustration): Riemann-Stieltjes sums with intermediate point
    I(P, lam) = sum_j W(t_j^lam) (W(t_j) - W(t_{j-1})),   t_j^lam = t_{j-1} + lam (t_j - t_{j-1})
converge in L^2 to  I_lam(t) = W(t)^2/2 + (lam - 1/2) t.
lam = 0: Ito (martingale), lam = 1/2: Stratonovich (ordinary chain rule), lam = 1: backward Ito.
The value W(t_j^lam) is generated with the Brownian-bridge refinement of Series 2 Ex. 6.
We show E|I(P, lam) - I_lam(t)|^2 -> 0 (rate dt) and E[I(P,lam)] = lam t.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import convergence as cv

rng = np.random.default_rng(2026)
t, M = 1.0, 20000
ms = 2 ** np.arange(2, 10); dts = t / ms
err = {f"lam={l}": [] for l in (0.0, 0.5, 1.0)}
for m in ms:
    h = t / m
    dW = np.sqrt(h) * rng.standard_normal((M, m))
    W = np.concatenate([np.zeros((M, 1)), np.cumsum(dW, 1)], 1)
    Z = rng.standard_normal((M, m))
    for l in (0.0, 0.5, 1.0):
        Wl = (1 - l) * W[:, :-1] + l * W[:, 1:] + np.sqrt(l * (1 - l) * h) * Z   # W(t_{j-1} + lam h)
        I = np.sum(Wl * dW, axis=1)
        exact = W[:, -1] ** 2 / 2 + (l - 0.5) * t
        err[f"lam={l}"].append(np.sqrt(np.mean((I - exact) ** 2)))
        if m == ms[-1]:
            print(f"lam={l}: E[I(P,lam)] = {I.mean():+.4f}  (exact lam*t = {l*t:.4f});  "
                  f"martingale <=> E = 0 <=> lam = 0")
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5,), ylabel=r"$\|I(P,\lambda)-I_\lambda(t)\|_{L^2}$",
                    title="Riemann sums with intermediate point",
                    filename=str(pathlib.Path(__file__).parent / "figures" / "lambda_integral.png"))

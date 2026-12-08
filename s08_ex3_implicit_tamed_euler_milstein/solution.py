"""
Series 8 - Ex. 3: dX = -X^5 dt + X dW, X0 = 1, T = 1  (superlinear, one-sided Lipschitz drift).
  implicit Euler:  Y_{n+1} + dt Y_{n+1}^5 = Y_n + Y_n dW_n     (Newton; F' = 1 + 5 dt y^4 > 0 -> unique root)
  tamed Euler:     Y_{n+1} = Y_n + dt b(Y_n)/(1 + dt|b(Y_n)|) + Y_n dW_n
  tamed Milstein:  tamed Euler + 1/2 Y_n (dW_n^2 - dt)            (L^1 sigma = sigma sigma' = x)
Reference: tamed Milstein with N_ref = 2^13 on the same paths; N = 2^4..2^9, M = 5000, RMS error.
Expected: implicit & tamed Euler order 1/2, tamed Milstein order 1.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, M = 2026, 1.0, 1.0, 5000
b = lambda x: -x**5; db = lambda x: -5 * x**4
s = lambda x: x;      ds = lambda x: 1 + 0 * x
rng = np.random.default_rng(seed)
Nref = 2**13; h = T / Nref; dW = bm.increments(M, Nref, h, rng)
Xref = sc.simulate(sc.tamed_milstein_step, X0, dW, h, b, s, ds)

def implicit_step(X, dWn, dt):            # theta = 1 on the drift, explicit diffusion
    return sc.theta_step(X, dWn, dt, b, s, theta=1.0, df=db)

Ns = 2 ** np.arange(4, 10); dts = T / Ns
err = {"implicit Euler": [], "tamed Euler": [], "tamed Milstein": []}
for dt in dts:
    dWc = bm.coarsen(dW, int(round(dt / h)))
    err["implicit Euler"].append(cv.strong_error(Xref, sc.simulate(implicit_step, X0, dWc, dt), "L2"))
    err["tamed Euler"].append(cv.strong_error(Xref, sc.simulate(sc.tamed_em_step, X0, dWc, dt, b, s), "L2"))
    err["tamed Milstein"].append(cv.strong_error(Xref, sc.simulate(sc.tamed_milstein_step, X0, dWc, dt, b, s, ds), "L2"))
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5, 1), ylabel=r"$(E|X_{ref}-Y_N|^2)^{1/2}$",
                    title=r"$dX=-X^5dt+XdW$", filename=str(pathlib.Path(__file__).parent / "figures" / "implicit_tamed.png"))

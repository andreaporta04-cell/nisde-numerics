"""
Series 10 - Ex. 3: GBM dX = mu X dt + sigma X dW, EM:  Y_{n+1} = (1 + mu dt + sigma dW_n) Y_n
  E[Y_N]   = (1 + mu dt)^N X0                       -> e^{mu T} X0
  E[Y_N^2] = ((1 + mu dt)^2 + sigma^2 dt)^N X0^2     -> e^{(2 mu + sigma^2) T} X0^2
Plot the weak error |E[Y_N] - E[X_T]| for mu = 2, sigma = 0.1, X0 = 1, T = 1, M = 1e4.
We also check the second moment (test function phi(x) = x^2).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, mu, sig, M = 2026, 1.0, 1.0, 2.0, 0.1, 10**4
f = lambda x: mu * x; g = lambda x: sig * x
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in range(5, 11)])
E1, E2 = X0 * np.exp(mu * T), X0**2 * np.exp((2 * mu + sig**2) * T)
err = {"MC, phi=x": [], "exact, phi=x": [], "MC, phi=x^2": [], "exact, phi=x^2": []}
for dt in dts:
    N = int(round(T / dt))
    Y = sc.simulate(sc.em_step, X0, bm.increments(M, N, dt, rng), dt, f, g)
    err["MC, phi=x"].append(abs(Y.mean() - E1))
    err["exact, phi=x"].append(abs((1 + mu * dt) ** N * X0 - E1))
    err["MC, phi=x^2"].append(abs((Y**2).mean() - E2))
    err["exact, phi=x^2"].append(abs(((1 + mu * dt) ** 2 + sig**2 * dt) ** N * X0**2 - E2))
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(1,),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "gbm_weak.png"),
                    title=r"EM weak error, GBM $\mu=2,\ \sigma=0.1$", ylabel="weak error")

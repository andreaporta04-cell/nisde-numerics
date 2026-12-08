"""
Series 10 - Ex. 4: Langevin / OU  dX = -mu X dt + sigma dW,  EM: Y_{n+1} = (1 - mu dt) Y_n + sigma dW_n
  E[Y_N]   = (1 - mu dt)^N X0                                        -> e^{-mu T} X0
  E[Y_N^2] = (1 - mu dt)^2 E[Y_n^2] + sigma^2 dt  (recursion)          -> e^{-2 mu T} X0^2 + sigma^2/(2 mu)(1 - e^{-2 mu T})
Weak error for mu = 2, sigma = 0.1, X0 = 1, T = 1, M = 1e4.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, schemes as sc, convergence as cv

seed, T, X0, mu, sig, M = 2026, 1.0, 1.0, 2.0, 0.1, 10**4
f = lambda x: -mu * x; g = lambda x: sig + 0 * x
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in range(4, 11)])
E1 = np.exp(-mu * T) * X0
E2 = np.exp(-2 * mu * T) * X0**2 + sig**2 / (2 * mu) * (1 - np.exp(-2 * mu * T))
err = {"MC, phi=x": [], "exact, phi=x": [], "exact, phi=x^2": []}; se = {"MC, phi=x": []}
for dt in dts:
    N = int(round(T / dt))
    Y = sc.simulate(sc.em_step, X0, bm.increments(M, N, dt, rng), dt, f, g)
    e, s = cv.weak_error(Y, E1); err["MC, phi=x"].append(e); se["MC, phi=x"].append(s)
    err["exact, phi=x"].append(abs((1 - mu * dt) ** N * X0 - E1))
    m2 = X0**2
    for _ in range(N):
        m2 = (1 - mu * dt) ** 2 * m2 + sig**2 * dt
    err["exact, phi=x^2"].append(abs(m2 - E2))
cv.print_table(dts, {**err, "MC std err": se["MC, phi=x"]})
cv.convergence_plot(dts, err, ref_orders=(1,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "langevin_weak.png"),
                    title=r"EM weak error, Langevin $\mu=2,\ \sigma=0.1$", ylabel="weak error")

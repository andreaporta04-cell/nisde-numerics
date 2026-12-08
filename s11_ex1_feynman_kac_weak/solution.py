"""
Series 11 - Ex. 1.3: PDE via Feynman-Kac + Euler-Maruyama on the augmented system (X, Y, Z)
    dX = theta (mu - X) ds + sigma dW,   dY = -c(X) Y ds,   dZ = f(s, X) Y ds,
    u(t, x) = E[phi(X_T) Y_T + Z_T]
with c(x) = cos^2 x, f(t, x) = e^{T-t}[(1 + 2 theta + cos^2 x) x^2 - 2 theta mu x - sigma^2], phi(x) = x^2.
Exact solution u(t, x) = e^{T-t} x^2.  T = 1, t = 0, x = 1, theta = 2, mu = 0.5, sigma = 0.3,
dt = 2^-k, k = 2..10.  Expected: weak order 1.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import convergence as cv

seed, T, t0, x0, th, mu, sig, M = 2026, 1.0, 0.0, 1.0, 2.0, 0.5, 0.3, 4 * 10**5
c = lambda x: np.cos(x) ** 2
f = lambda t, x: np.exp(T - t) * ((1 + 2 * th + np.cos(x) ** 2) * x**2 - 2 * th * mu * x - sig**2)
u_exact = np.exp(T - t0) * x0**2
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in range(2, 11)]) * (T - t0)

err, se = {"EM on (X,Y,Z)": []}, {"EM on (X,Y,Z)": []}
for dt in dts:
    N = int(round((T - t0) / dt))
    X = np.full(M, x0); Y = np.ones(M); Z = np.zeros(M)
    for n in range(N):
        tn = t0 + n * dt
        dW = np.sqrt(dt) * rng.standard_normal(M)
        # all right-hand sides evaluated at the OLD values (explicit EM on the whole system)
        X, Y, Z = X + th * (mu - X) * dt + sig * dW, Y - c(X) * Y * dt, Z + f(tn, X) * Y * dt
    e, s = cv.weak_error(X**2 * Y + Z, u_exact)
    err["EM on (X,Y,Z)"].append(e); se["EM on (X,Y,Z)"].append(s)
cv.print_table(dts, {**err, "MC std err": se["EM on (X,Y,Z)"]})
cv.convergence_plot(dts, err, ref_orders=(1,), stat_err=se,
                    filename=str(pathlib.Path(__file__).parent / "figures" / "feynman_kac_weak.png"),
                    title="Feynman-Kac + EM: weak error at (t,x)=(0,1)", ylabel=r"$|E[\phi(X_N,Y_N,Z_N)]-u(0,1)|$")

"""
Series 10 - Ex. 5: fully implicit weak scheme (drift AND diffusion at t_{n+1})
    Y_{n+1} = Y_n + a_hat(Y_{n+1}) dt + b(Y_{n+1}) xi_n,   a_hat = a - b b',  P(xi = +-sqrt(dt)) = 1/2.
WHY the correction -b b'?  b(Y_{n+1}) xi = b(Y_n) xi + b'(Y_n) b(Y_n) xi^2 + ...  and E[xi^2] = dt:
evaluating the diffusion at the END point adds a spurious drift + b b' dt, which a_hat removes
(it is the Ito <-> "backward Ito" conversion).  Without it the scheme converges to the WRONG SDE.

GBM: a(x) = mu x, b(x) = sigma x  ->  a_hat(x) = (mu - sigma^2) x, the scheme is linear:
    Y_{n+1} = Y_n / (1 - (mu - sigma^2) dt - sigma xi_n)        (with a: replace mu - sigma^2 by mu)
E[Y_N] is even computable exactly: E[1/(1-c-sigma xi)] = 1/2 [1/(1-c-s) + 1/(1-c+s)], s = sigma sqrt(dt).
mu = -1, sigma = 0.3, X0 = 1, T = 1, M = 1e5.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, convergence as cv

seed, T, X0, mu, sig, M = 2026, 1.0, 1.0, -1.0, 0.3, 10**5
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in range(4, 11)])
EX = X0 * np.exp(mu * T)

def exact_mean(c, dt):
    s = sig * np.sqrt(dt); N = int(round(T / dt))
    return X0 * (0.5 * (1 / (1 - c - s) + 1 / (1 - c + s))) ** N

err = {"a_hat (MC)": [], "a_hat (exact)": [], "a (MC)": [], "a (exact)": []}
for dt in dts:
    N = int(round(T / dt))
    Yh = np.full(M, X0); Ya = np.full(M, X0)
    for n in range(N):
        xi = bm.two_point(M, dt, rng)
        Yh = Yh / (1 - (mu - sig**2) * dt - sig * xi)
        Ya = Ya / (1 - mu * dt - sig * xi)
    err["a_hat (MC)"].append(abs(Yh.mean() - EX)); err["a (MC)"].append(abs(Ya.mean() - EX))
    err["a_hat (exact)"].append(abs(exact_mean((mu - sig**2) * dt, dt) - EX))
    err["a (exact)"].append(abs(exact_mean(mu * dt, dt) - EX))
cv.print_table(dts, err)
print(f"  limit of the scheme with a (no correction): E = e^{{(mu+sigma^2)T}} = {np.exp((mu+sig**2)*T):.5f}"
      f"  vs exact E[X_T] = {EX:.5f}  -> error does NOT go to 0 ({abs(np.exp((mu+sig**2)*T)-EX):.4f})")
cv.convergence_plot(dts, err, ref_orders=(1,),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "implicit_weak.png"),
                    title=r"Implicit weak scheme: $\hat a = a - bb'$ vs $a$", ylabel=r"$|E[Y_N]-E[X_T]|$")

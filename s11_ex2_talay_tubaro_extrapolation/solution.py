"""
Series 11 - Ex. 2: Talay-Tubaro (Richardson) extrapolation of Euler-Maruyama for OU
    dX = theta (mu - X) dt + sigma dW,  P = E[X_T] = mu + (x0 - mu) e^{-theta T}.
If  P_dt - P = A1 dt + A2 dt^2 + A3 dt^3 + ...  then
    P_TT2 = 2 P_dt - P_2dt                       (A1 cancels)          -> order 2
    P_TT3 = (8 P_dt - 6 P_2dt + P_4dt) / 3       (A1, A2 cancel)       -> order 3
Coarse paths use the SAME Brownian path: dW_2dt = dW_{2j} + dW_{2j+1}, etc.

Monte Carlo needs a HUGE M (the prof uses 5e7) because TT3 errors are ~1e-6.
Here: M paths in chunks (default 4e6, ~1 min) + the EXACT means of EM
(for OU the mean is deterministic: E[Y_{n+1}] = E[Y_n] + theta (mu - E[Y_n]) dt), which shows the
clean rates 1, 2, 3 without any statistical error.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import convergence as cv

seed, T, x0, th, mu, sig = 2026, 1.0, 1.0, 1.3, 0.5, 0.3
M, chunk = 4 * 10**6, 10**6                # increase M (e.g. 5e7) if you have time
rng = np.random.default_rng(seed)
dts = np.array([2.0**-k for k in range(2, 6)])
P = mu + (x0 - mu) * np.exp(-th * T)

def em_mean_exact(dt):
    m = x0
    for _ in range(int(round(T / dt))):
        m = m + th * (mu - m) * dt
    return m

def em_mean_mc(dt):
    """Returns MC estimates of E[Y_N] on dt, 2dt, 4dt using the SAME Brownian paths."""
    N = int(round(T / dt)); s = np.zeros(3)
    for _ in range(M // chunk):
        dW = np.sqrt(dt) * rng.standard_normal((chunk, N))
        for i, r in enumerate((1, 2, 4)):
            dWr = dW.reshape(chunk, N // r, r).sum(axis=2); h = r * dt
            Y = np.full(chunk, x0)
            for n in range(N // r):
                Y = Y + th * (mu - Y) * h + sig * dWr[:, n]
            s[i] += Y.sum()
    return s / M

res = {k: [] for k in ("EM (MC)", "TT2 (MC)", "TT3 (MC)", "EM (exact)", "TT2 (exact)", "TT3 (exact)")}
for dt in dts:
    p1, p2, p4 = em_mean_mc(dt)
    e1, e2, e4 = (em_mean_exact(r * dt) for r in (1, 2, 4))
    for tag, (a, b, c) in (("MC", (p1, p2, p4)), ("exact", (e1, e2, e4))):
        res[f"EM ({tag})"].append(abs(a - P))
        res[f"TT2 ({tag})"].append(abs(2 * a - b - P))
        res[f"TT3 ({tag})"].append(abs((8 * a - 6 * b + c) / 3 - P))
cv.print_table(dts, res)
print(f"  MC standard error ~ sigma_X / sqrt(M) = {sig*np.sqrt((1-np.exp(-2*th*T))/(2*th))/np.sqrt(M):.1e}"
      "  (but the coupling of dt/2dt/4dt reduces the error of the TT combinations)")
cv.convergence_plot(dts, {k: v for k, v in res.items() if "exact" in k}, ref_orders=(1, 2, 3),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "talay_tubaro_exact.png"),
                    title="Talay-Tubaro, exact EM means", ylabel=r"$|P_{\Delta t}-P|$")
cv.convergence_plot(dts, {k: v for k, v in res.items() if "MC" in k}, ref_orders=(1, 2, 3),
                    filename=str(pathlib.Path(__file__).parent / "figures" / "talay_tubaro_mc.png"),
                    title=f"Talay-Tubaro, Monte Carlo (M={M:.0e})", ylabel=r"$|P_{\Delta t}-P|$")

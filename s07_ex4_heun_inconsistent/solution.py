"""
Series 7 - Ex. 4: stochastic Heun is NOT consistent for dX = 2 X dW, X0 = 1.
    Ybar = Y(1 + 2 dW),   Y_{n+1} = Y + 1/2 (2Y + 2 Ybar) dW = Y (1 + 2 dW + 2 dW^2)
    E[Y_{n+1}] = (1 + 2 dt) E[Y_n]  ->  E[Y_N] = (1 + 2 dt)^N -> e^{2T}  !=  E[X_T] = 1  (X is a martingale).
Heun = trapezoidal rule = converges to the STRATONOVICH solution, whose Ito drift is + 1/2 sigma sigma' = 2X.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm

seed, T, M = 2026, 1.0, 10**6
rng = np.random.default_rng(seed)
print(f"{'dt':>10s} {'E[Y_N] MC':>12s} {'(1+2dt)^N':>12s} {'E[X_T]':>8s}")
for k in range(2, 9):
    dt = 2.0**-k; N = int(round(T / dt)); Y = np.ones(M)
    for n in range(N):
        dW = np.sqrt(dt) * rng.standard_normal(M)
        Ybar = Y * (1 + 2 * dW)
        Y = Y + 0.5 * (2 * Y + 2 * Ybar) * dW
    print(f"{dt:10.4f} {Y.mean():12.4f} {(1 + 2 * dt) ** N:12.4f} {1:8d}")
print(f"limit e^(2T) = {np.exp(2 * T):.4f}: the scheme converges to the Stratonovich SDE dX = 2X o dW")

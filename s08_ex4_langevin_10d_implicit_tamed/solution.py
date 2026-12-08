"""
Series 8 - Ex. 4: dX = (X - |X|^2 X) dt + dW in R^d, d = 10, X0 = 0, T = 1 (additive noise).
  implicit Euler:  Y_{n+1} - dt b(Y_{n+1}) = Y_n + dW_n,  Newton with Jacobian
                   J(y) = I - dt Db(y),  Db(y) = (1 - |y|^2) I - 2 y y^T
  tamed Euler:     Y_{n+1} = Y_n + dt b(Y_n)/(1 + dt |b(Y_n)|) + dW_n
Reference: tamed Euler on N_ref = 2^13; N = 2^4..2^9, M = 5000, RMS error.
Additive noise -> EM-type schemes have strong order 1 (Milstein correction is zero).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import convergence as cv

seed, T, d, M = 2026, 1.0, 10, 5000
rng = np.random.default_rng(seed)
b = lambda x: x - np.sum(x**2, axis=-1, keepdims=True) * x
Nref = 2**13; h = T / Nref
# Memory: storing all increments would need M*Nref*d*8 bytes = 3.3 GB.  Instead we generate the
# fine increments ON THE FLY and feed every coarse scheme the sum of its r fine increments
# (same Brownian path for reference and coarse schemes, as in the prof's codes).

def tamed_step(Y, dWn, dt):
    bY = b(Y)
    return Y + dt * bY / (1 + dt * np.linalg.norm(bY, axis=1, keepdims=True)) + dWn

I = np.eye(d)
def implicit_step(Y, dWn, dt, tol=1e-12):
    rhs = Y + dWn; Z = rhs.copy()
    for _ in range(50):
        F = Z - dt * b(Z) - rhs
        r2 = np.sum(Z**2, axis=1)[:, None, None]
        J = I - dt * ((1 - r2) * I - 2 * Z[:, :, None] * Z[:, None, :])
        dZ = np.linalg.solve(J, F[..., None])[..., 0]
        Z = Z - dZ
        if np.max(np.abs(dZ)) < tol:
            break
    return Z

Ns = 2 ** np.arange(4, 10); dts = T / Ns; rs = Nref // Ns
Xref = np.zeros((M, d))
Yimp = {r: np.zeros((M, d)) for r in rs}; Ytam = {r: np.zeros((M, d)) for r in rs}
acc = {r: np.zeros((M, d)) for r in rs}
for n in range(Nref):
    dWn = np.sqrt(h) * rng.standard_normal((M, d))
    Xref = tamed_step(Xref, dWn, h)
    for r in rs:
        acc[r] += dWn
        if (n + 1) % r == 0:
            Yimp[r] = implicit_step(Yimp[r], acc[r], r * h)
            Ytam[r] = tamed_step(Ytam[r], acc[r], r * h)
            acc[r][:] = 0.0

err = {"implicit Euler": [cv.strong_error(Xref, Yimp[r], "L2") for r in rs],
       "tamed Euler": [cv.strong_error(Xref, Ytam[r], "L2") for r in rs]}
cv.print_table(dts, err)
cv.convergence_plot(dts, err, ref_orders=(0.5, 1), ylabel=r"$(E\|X_{ref}-Y_N\|^2)^{1/2}$",
                    title=r"$dX=(X-\|X\|^2X)dt+dW$, $d=10$",
                    filename=str(pathlib.Path(__file__).parent / "figures" / "langevin10d.png"))

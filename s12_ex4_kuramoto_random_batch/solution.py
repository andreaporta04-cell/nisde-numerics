"""
Series 12 - Ex. 4: noisy Kuramoto model, Euler-Maruyama vs Random Batch Euler.
    d theta^i = kappa/M sum_j sin(theta^j - theta^i) dt + s0 dW^i
O(M) drift:  (1/M) sum_j sin(theta^j - theta^i) = S cos(theta^i) - C sin(theta^i),
             C = mean cos(theta^j),  S = mean sin(theta^j).
Random batch: at each step random partition in M/p batches of size p (random permutation),
    F_i^RB = kappa (M-1) / (M (p-1)) * sum_{j in C(i), j != i} sin(theta^j - theta^i)   (unbiased).
T = 1, M = 32, p = 4, kappa = 2, s0 = 0.5, xi ~ U(-pi, pi), dt = 2^-k (k=3..7), R = 128,
reference: EM with dt_ref = 2^-11, same initial data and Brownian paths.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from common import brownian as bm, convergence as cv

seed, T, M, p, kappa, s0, R = 2026, 1.0, 32, 4, 2.0, 0.5, 128
rng = np.random.default_rng(seed)
out = pathlib.Path(__file__).parent / "figures"

def drift_full(th):                       # th: (R, M) -> O(M) per realisation
    C = np.cos(th).mean(axis=1, keepdims=True); S = np.sin(th).mean(axis=1, keepdims=True)
    return kappa * (S * np.cos(th) - C * np.sin(th))

def drift_rb(th):
    perm = np.argsort(rng.random(th.shape), axis=1)             # one uniform permutation per realisation
    thp = np.take_along_axis(th, perm, axis=1).reshape(R, M // p, p)   # consecutive blocks = batches
    Sb = np.sin(thp).sum(axis=2, keepdims=True); Cb = np.cos(thp).sum(axis=2, keepdims=True)
    # sum_{j in batch} sin(th_j - th_i) = Sb cos(th_i) - Cb sin(th_i)   (the j = i term is sin 0 = 0)
    Fp = kappa * (M - 1) / (M * (p - 1)) * (Sb * np.cos(thp) - Cb * np.sin(thp))
    F = np.empty_like(th)
    np.put_along_axis(F, perm, Fp.reshape(R, M), axis=1)       # back to the original particle order
    return F

theta0 = rng.uniform(-np.pi, np.pi, size=(R, M))
k_ref = 11; h = 2.0**-k_ref; Nf = int(round(T / h))
dW = bm.increments(R * M, Nf, h, rng)                          # (R*M, Nf)

def run(dt, drift):
    dWc = bm.coarsen(dW, int(round(dt / h))).reshape(R, M, -1)
    th = theta0.copy()
    for n in range(dWc.shape[2]):
        th = th + drift(th) * dt + s0 * dWc[:, :, n]
    return th

Yref = run(h, drift_full)
dts = np.array([2.0**-k for k in range(3, 8)])
E = {"E_EM (EM vs ref)": [], "E_RB (RB vs ref)": [], "E_batch (RB vs EM)": []}
rms = lambda a: np.sqrt(np.mean(a**2))
for dt in dts:
    Y, Z = run(dt, drift_full), run(dt, drift_rb)
    E["E_EM (EM vs ref)"].append(rms(Y - Yref)); E["E_RB (RB vs ref)"].append(rms(Z - Yref))
    E["E_batch (RB vs EM)"].append(rms(Z - Y))
cv.print_table(dts, E)
cv.convergence_plot(dts, E, ref_orders=(0.5, 1), filename=str(out / "kuramoto_rb.png"),
                    title=f"Kuramoto: EM vs Random Batch (M={M}, p={p})", ylabel="RMS error at T")

# unbiasedness check (point 2): average the RB force over many partitions for one configuration
th = theta0[:1].repeat(R, axis=0)
Fmean = np.mean([drift_rb(th) for _ in range(400)], axis=(0, 1))
print(f"  unbiasedness: max |E_C[F_RB] - F| over particles = {np.max(np.abs(Fmean - drift_full(th)[0])):.2e}"
      f"   (max |F| = {np.max(np.abs(drift_full(th)[0])):.2f})")

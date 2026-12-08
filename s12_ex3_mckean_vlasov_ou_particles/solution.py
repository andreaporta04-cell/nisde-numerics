"""
Series 12 - Ex. 3: McKean-Vlasov OU  dX = (E[X] - X) dt + s0 dW  and its particle system
    dX^{i,M} = (m^M - X^{i,M}) dt + s0 dW^i,   m^M = (1/M) sum_j X^{j,M},   xi = 0.

EXACT solutions (point 2), with J^i_t = int_0^t e^{-(t-s)} dW^i_s  and bars = empirical means over i:
    mean-field limit:   X^i_t     = s0 J^i_t                         (E[X_t] = E[xi] = 0)
    particle system:    m^M_t     = s0 Wbar_t        (the interaction cancels in the sum)
                        X^{i,M}_t = s0 Wbar_t + s0 (J^i_t - Jbar_t)
    =>  E|X^{i,M}_T - X^i_T|^2 = s0^2/M * E|W_T - J_T|^2 = s0^2/M * (T - 2(1-e^{-T}) + (1-e^{-2T})/2)

(3) time error of EM for M = 32, dt = 2^-k, k = 2..7, R = 512, same Brownian paths (exact vs EM).
(4) particle error vs M = 2^3..2^10, and total error E_tot(dt, M=32) which does NOT vanish as dt -> 0.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import brownian as bm, convergence as cv

seed, T, s0, R = 2026, 1.0, 1.0, 512
out = pathlib.Path(__file__).parent / "figures"; out.mkdir(exist_ok=True)
rng = np.random.default_rng(seed)

# ---------------------------------------------------------------- (3) time discretisation error
M, kmax = 32, 7
h = 2.0**-kmax; Nf = int(round(T / h))
dW, dJ = bm.ou_increments(h, R * M, Nf, rng, a=1.0)       # fine increments of (W, J), jointly Gaussian
J_T = np.zeros(R * M)
for n in range(Nf):                                        # J_{t+h} = e^{-h} J_t + int_t^{t+h} e^{-(t+h-s)} dW
    J_T = np.exp(-h) * J_T + dJ[:, n]
W_T = dW.sum(axis=1)
W_T, J_T = W_T.reshape(R, M), J_T.reshape(R, M)
X_ips = s0 * W_T.mean(axis=1, keepdims=True) + s0 * (J_T - J_T.mean(axis=1, keepdims=True))   # exact IPS
X_mf = s0 * J_T                                                                                # exact MV limit

dts = np.array([2.0**-k for k in range(2, kmax + 1)])
E_time, E_tot = [], []
for dt in dts:
    dWc = bm.coarsen(dW, int(round(dt / h))).reshape(R, M, -1)    # same Brownian paths, coarse grid
    Y = np.zeros((R, M))                                           # xi = 0
    for n in range(dWc.shape[2]):
        Y = Y + (Y.mean(axis=1, keepdims=True) - Y) * dt + s0 * dWc[:, :, n]   # EM, O(M) per step
    E_time.append(np.sqrt(np.mean((Y - X_ips) ** 2)))
    E_tot.append(np.sqrt(np.mean((Y - X_mf) ** 2)))
cv.print_table(dts, {"E_time (M=32)": E_time, "E_tot (M=32)": E_tot})
part_th = s0 * np.sqrt((T - 2 * (1 - np.exp(-T)) + (1 - np.exp(-2 * T)) / 2) / M)
print(f"  theoretical particle error for M=32: {part_th:.4e}  (= plateau of E_tot)")
cv.convergence_plot(dts, {"E_time: EM vs exact IPS": E_time}, ref_orders=(0.5, 1),
                    filename=str(out / "time_error.png"), title="EM for the particle system (M=32)",
                    ylabel="RMS error at T")

fig, ax = plt.subplots()
ax.loglog(dts, E_time, "o-", label=r"$E_{time}$ (vs exact IPS)")
ax.loglog(dts, E_tot, "s-", label=r"$E_{tot}$ (vs mean-field limit)")
ax.axhline(part_th, color="k", ls=":", label=rf"particle error $\sqrt{{c/M}}$ = {part_th:.3f}")
ax.set_xlabel(r"$\Delta t$"); ax.set_ylabel("RMS error"); ax.legend(); ax.grid(alpha=.3, which="both")
fig.tight_layout(); fig.savefig(out / "total_error.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- (4) particle error vs M
Ms = 2 ** np.arange(3, 11)
cov = np.array([[T, 1 - np.exp(-T)], [1 - np.exp(-T), (1 - np.exp(-2 * T)) / 2]])
L = np.linalg.cholesky(cov)
E_part = []
for Mi in Ms:
    G = rng.standard_normal((R, Mi, 2)) @ L.T          # (W_T, J_T) for each particle, exactly
    W, J = G[..., 0], G[..., 1]
    Xips = s0 * W.mean(axis=1, keepdims=True) + s0 * (J - J.mean(axis=1, keepdims=True))
    E_part.append(np.sqrt(np.mean((Xips - s0 * J) ** 2)))
cv.print_table(Ms, {"E_part(M)": E_part}, xname="M")
cv.convergence_plot(Ms, {"E_part": E_part}, ref_orders=(-0.5,), filename=str(out / "particle_error.png"),
                    title="Propagation of chaos: particle error", xlabel="M", ylabel="RMS error at T")

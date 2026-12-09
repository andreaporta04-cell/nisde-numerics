"""
NISDE - Test 2 (December 9, 2026) - Exercise 1, point 2
Andrea Porta

SDE:  dX^1 = dW^1,  dX^2 = X^1 dW^2,  X_0 = (0,0),  T = 1.
Schemes on the grid t_n = n h:
  EM                    : Y1 += dW1,  Y2 += Y1 dW2
  "commutative" Milstein: Y1 += dW1,  Y2 += Y1 dW2 + 1/2 dW1 dW2       (1.2)
Reference: Euler-Maruyama with a very small step dt_ref = 2^-16, on the SAME Brownian paths
(coarse increments = sums of the fine increments).
Strong terminal error: (E|X_T - Y_N|^2)^{1/2}, M = 1000 realizations.

Expected (see point 3): both schemes have strong order 1/2, with
   RMS_EM  = sqrt(T h / 2),      RMS_Mil,comm = sqrt(T h) / 2.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

seed = 2026
T, M = 1.0, 1000
k_ref = 16                      # dt_ref = 2^-16
ks = np.arange(1, 9)            # h = 2^-1 ... 2^-8
hs = T * 2.0 ** (-ks)
rng = np.random.default_rng(seed)

N_ref = 2 ** k_ref
dt_ref = T / N_ref
batch = 100                     # paths per batch (memory: 100 x 65536 x 2 doubles ~ 100 MB)

sq_err = {"EM": np.zeros(len(ks)), "Milstein (commutative)": np.zeros(len(ks))}
for b in range(M // batch):
    dW1 = np.sqrt(dt_ref) * rng.standard_normal((batch, N_ref))
    dW2 = np.sqrt(dt_ref) * rng.standard_normal((batch, N_ref))

    # reference: EM on the fine grid (Y1 is exact: it is W^1 itself)
    W1 = np.concatenate([np.zeros((batch, 1)), np.cumsum(dW1, axis=1)], axis=1)
    Xref1 = W1[:, -1]
    Xref2 = np.sum(W1[:, :-1] * dW2, axis=1)

    for i, k in enumerate(ks):
        r = 2 ** (k_ref - k)                       # fine steps per coarse step
        D1 = dW1.reshape(batch, -1, r).sum(axis=2)  # coarse increments of the SAME path
        D2 = dW2.reshape(batch, -1, r).sum(axis=2)
        Y1 = np.concatenate([np.zeros((batch, 1)), np.cumsum(D1, axis=1)], axis=1)  # Y1_n = W1(t_n)
        Y2_em = np.sum(Y1[:, :-1] * D2, axis=1)
        Y2_mil = Y2_em + 0.5 * np.sum(D1 * D2, axis=1)
        # |X_T - Y_N|^2 (first component is exact, but we keep it for completeness)
        sq_err["EM"][i] += np.sum((Xref1 - Y1[:, -1]) ** 2 + (Xref2 - Y2_em) ** 2)
        sq_err["Milstein (commutative)"][i] += np.sum((Xref1 - Y1[:, -1]) ** 2 + (Xref2 - Y2_mil) ** 2)

err = {k: np.sqrt(v / M) for k, v in sq_err.items()}
rates = {k: np.polyfit(np.log(hs), np.log(v), 1)[0] for k, v in err.items()}

print(f"{'h':>10s} {'EM':>12s} {'sqrt(h/2)':>12s} {'Mil comm':>12s} {'sqrt(h)/2':>12s}")
for i, h in enumerate(hs):
    print(f"{h:10.4e} {err['EM'][i]:12.4e} {np.sqrt(T*h/2):12.4e} "
          f"{err['Milstein (commutative)'][i]:12.4e} {np.sqrt(T*h)/2:12.4e}")
for k, p in rates.items():
    print(f"observed strong order {k}: {p:.3f}")
print(f"(reference EM error ~ sqrt(dt_ref/2) = {np.sqrt(dt_ref/2):.1e}, negligible)")

fig, ax = plt.subplots(figsize=(6.8, 4.8))
ax.loglog(hs, err["EM"], "o-", label=f"Euler-Maruyama (order {rates['EM']:.2f})")
ax.loglog(hs, err["Milstein (commutative)"], "s-",
          label=f"commutative Milstein (1.2) (order {rates['Milstein (commutative)']:.2f})")
ax.loglog(hs, np.sqrt(T * hs / 2), "k--", lw=1, label=r"theory EM: $\sqrt{Th/2}$")
ax.loglog(hs, np.sqrt(T * hs) / 2, "k:", lw=1, label=r"theory (1.2): $\sqrt{Th}/2$")
ax.loglog(hs, 0.3 * hs, "r-.", lw=1, label=r"$h^1$ (for comparison)")
ax.set_xlabel(r"$h=\Delta t$"); ax.set_ylabel(r"$(E|X_T-Y_N|^2)^{1/2}$")
ax.set_title("Strong error at T=1, M=1000, reference EM with $\\Delta t=2^{-16}$")
ax.grid(True, which="both", alpha=.3); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/point2_strong_error.png", dpi=150)

"""
NISDE - Test 2 (December 9, 2026) - Exercise 1, point 4
Andrea Porta

Full Milstein scheme for  dX^1 = dW^1,  dX^2 = X^1 dW^2  (non-commutative noise):
    Y1_{n+1} = Y1_n + dW1_n,      Y2_{n+1} = Y2_n + Y1_n dW2_n + I^{1,2}_n          (1.3)
with the iterated integral I^{1,2}_n approximated by the truncated Fourier formula (1.4):
    I^(p) = 1/2 dW1 dW2 + sqrt(h rho_p) (mu_{1,p} dW2 - mu_{2,p} dW1)
            + h/(2 pi) sum_{r=1}^p 1/r [ xi_{1,r}(eta_{2,r} + sqrt(2/h) dW2) - xi_{2,r}(eta_{1,r} + sqrt(2/h) dW1) ],
    rho_p = 1/12 - 1/(2 pi^2) sum_{r=1}^p 1/r^2.
Studied cutoffs: P = 2, 8, 32 (fixed) and P = ceil(c/h) (c = 1).

COUPLING / REFERENCE.
The Fourier formula is the truncation of one infinite series (the Fourier expansion of the Brownian
bridge on [t_n, t_{n+1}]).  The mu-term represents the tail of the part linear in dW:
    sqrt(rho_p) mu_{j,p} = 1/(pi sqrt 2) * sum_{r>p} xi_{j,r}/r       (variance = rho_p, check:
    1/(2 pi^2) sum_{r>p} 1/r^2 = 1/12 - 1/(2 pi^2) sum_{r<=p} 1/r^2 = rho_p).
So, to approximate the SAME I^{1,2}_n with different cutoffs we use the SAME xi_{j,r}, eta_{j,r}
(r <= P_ref) and we build mu_{j,p} consistently:
    sqrt(rho_p) mu_{j,p} = 1/(pi sqrt 2) sum_{r=p+1}^{P_ref} xi_{j,r}/r + sqrt(rho_{P_ref}) mu_{j,P_ref}.
Then mu_{j,p} ~ N(0,1) for every p (exactly as required), and all approximations are coupled.
Reference solution: the same scheme with P_ref = 1024 (>= 256).
Remark: for this SDE the update (1.3) with the EXACT I^{1,2}_n is the exact increment of X
(X^1 = W^1 and X^2_{t_{n+1}} - X^2_{t_n} = X^1_{t_n} dW2_n + I^{1,2}_n), so the only error of the
reference is the Fourier truncation at P_ref; a smaller dt would not improve it.  This is why the
reference is computed on the same grid (with the very large cutoff P_ref).

Theory (Kloeden-Platen): with the mu-correction,
    I^(p) - I = -(h/(2 pi)) sum_{r>p} 1/r (xi_{1,r} eta_{2,r} - xi_{2,r} eta_{1,r}),
    E|I^(p) - I|^2 = h^2/(2 pi^2) sum_{r>p} 1/r^2  <=  h^2/(2 pi^2 p).
Errors on different steps are independent with zero mean, hence
    E|X_T - Y_N|^2 = N h^2/(2 pi^2) sum_{r>p} 1/r^2 ~ T h /(2 pi^2 P)
 -> fixed P:     RMS ~ sqrt(T h/(2 pi^2 P)) = O(h^{1/2})   (constant reduced by 1/sqrt(P))
 -> P = c/h :    RMS ~ h sqrt(T/(2 pi^2 c)) = O(h)        (strong order 1 of Milstein recovered)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

seed = 2026
T, M = 1.0, 1000
P_ref = 1024
c = 1.0
ks = np.arange(1, 8)                    # h = 2^-1 ... 2^-7  (P = c/h <= 128 << P_ref)
hs = T * 2.0 ** (-ks)
fixed_P = [2, 8, 32]
rng = np.random.default_rng(seed)

r = np.arange(1, P_ref + 1)
inv_r2_cum = np.cumsum(1.0 / r**2)
def rho(p):                             # rho_p (p >= 1); rho_0 = 1/12
    return 1 / 12 - inv_r2_cum[p - 1] / (2 * np.pi**2) if p > 0 else 1 / 12

def iterated_integrals(dW1, dW2, h, Ps):
    """Coupled Fourier approximations I^(p) of I^{1,2} on one step, for p in Ps and p = P_ref."""
    m = dW1.size
    xi1, xi2 = rng.standard_normal((m, P_ref)), rng.standard_normal((m, P_ref))
    eta1, eta2 = rng.standard_normal((m, P_ref)), rng.standard_normal((m, P_ref))
    mu1_ref, mu2_ref = rng.standard_normal(m), rng.standard_normal(m)
    A = np.cumsum((xi1 * eta2 - xi2 * eta1) / r, axis=1)      # sum_{r<=p} 1/r (xi1 eta2 - xi2 eta1)
    B1 = np.cumsum(xi1 / r, axis=1); B2 = np.cumsum(xi2 / r, axis=1)
    out = {}
    for p in list(Ps) + [P_ref]:
        # coupled tail term sqrt(rho_p) mu_{j,p}
        t1 = (B1[:, -1] - B1[:, p - 1]) / (np.pi * np.sqrt(2)) + np.sqrt(rho(P_ref)) * mu1_ref
        t2 = (B2[:, -1] - B2[:, p - 1]) / (np.pi * np.sqrt(2)) + np.sqrt(rho(P_ref)) * mu2_ref
        out[p] = (0.5 * dW1 * dW2 + np.sqrt(h) * (t1 * dW2 - t2 * dW1)
                  + h / (2 * np.pi) * (A[:, p - 1]
                                       + np.sqrt(2 / h) * (B1[:, p - 1] * dW2 - B2[:, p - 1] * dW1)))
    return out

labels = [f"P = {p}" for p in fixed_P] + [f"P = ceil({c:g}/h)", "commutative Milstein (1.2)"]
err = {lab: [] for lab in labels}
for h in hs:
    N = int(round(T / h)); Pc = int(np.ceil(c / h)); Ps = sorted(set(fixed_P + [Pc]))
    Y1 = np.zeros(M)
    Y2 = {p: np.zeros(M) for p in Ps + [P_ref]}; Y2c = np.zeros(M)
    for n in range(N):
        dW1 = np.sqrt(h) * rng.standard_normal(M); dW2 = np.sqrt(h) * rng.standard_normal(M)
        I = iterated_integrals(dW1, dW2, h, Ps)
        for p in Ps + [P_ref]:
            Y2[p] += Y1 * dW2 + I[p]
        Y2c += Y1 * dW2 + 0.5 * dW1 * dW2
        Y1 = Y1 + dW1                    # first component: exact (Y1_n = W1(t_n))
    rms = lambda a: np.sqrt(np.mean((a - Y2[P_ref]) ** 2))   # first components coincide
    for p in fixed_P:
        err[f"P = {p}"].append(rms(Y2[p]))
    err[f"P = ceil({c:g}/h)"].append(rms(Y2[Pc]))
    err["commutative Milstein (1.2)"].append(rms(Y2c))

err = {k: np.array(v) for k, v in err.items()}
rates = {k: np.polyfit(np.log(hs), np.log(v), 1)[0] for k, v in err.items()}

def theory(h, p):                        # sqrt(T h/(2 pi^2) sum_{p<r<=P_ref} 1/r^2)
    return np.sqrt(T * h / (2 * np.pi**2) * (inv_r2_cum[-1] - inv_r2_cum[p - 1]))

print(f"{'h':>9s}" + "".join(f"{k:>22s}" for k in err))
for i, h in enumerate(hs):
    print(f"{h:9.3e}" + "".join(f"{err[k][i]:22.4e}" for k in err))
for k, p in rates.items():
    print(f"observed strong order {k:>28s}: {p:.3f}")
print("theory check (h = 2^-7):", {p: f"{theory(hs[-1], p):.3e}" for p in fixed_P},
      f"P=ceil(c/h): {theory(hs[-1], int(np.ceil(c/hs[-1]))):.3e}")

fig, ax = plt.subplots(figsize=(7.2, 5.2))
mk = "o^sdv"
for j, k in enumerate(err):
    ax.loglog(hs, err[k], mk[j] + "-", label=f"{k} (order {rates[k]:.2f})")
for p in fixed_P:
    ax.loglog(hs, theory(hs, p), "k:", lw=.8)
ax.loglog(hs, [theory(h, int(np.ceil(c / h))) for h in hs], "k--", lw=.8,
          label=r"theory $\sqrt{\frac{Th}{2\pi^2}\sum_{r>P}r^{-2}}$")
ax.loglog(hs, np.sqrt(T * hs) / 2, "k-.", lw=.8, label=r"theory (1.2): $\sqrt{Th}/2$")
ax.set_xlabel(r"$h=\Delta t$"); ax.set_ylabel(r"$(E|X_T-Y_N|^2)^{1/2}$")
ax.set_title(f"Full Milstein with Fourier Levy area, M={M}, reference P_ref={P_ref}", fontsize=10)
ax.grid(True, which="both", alpha=.3); ax.legend(fontsize=7.5)
fig.tight_layout(); fig.savefig("figures/point4_strong_error.png", dpi=150)

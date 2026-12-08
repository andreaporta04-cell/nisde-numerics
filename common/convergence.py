"""
Error estimators, rate fitting and the standard log-log convergence plot.

STRONG error (Lecture 8):   e_s(dt) = E|X_T - Y_N|          (or RMS: sqrt(E|X_T - Y_N|^2))
WEAK error   (Lecture 12):  e_w(dt) = |E[phi(X_T)] - E[phi(Y_N)]|

Rule of thumb for the plots asked by the prof:
  * loglog of error vs dt,
  * reference lines C dt^p for the theoretical order(s),
  * observed order = slope of a least-squares fit of log(err) vs log(dt).
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def strong_error(X_exact, Y, kind="L1"):
    """Monte Carlo strong error at final time. kind='L1' -> E|.|, 'L2' -> sqrt(E|.|^2).
    For vector states (M, d) the Euclidean norm is used."""
    diff = np.asarray(X_exact) - np.asarray(Y)
    if diff.ndim > 1:
        diff = np.linalg.norm(diff, axis=-1)
    return np.mean(np.abs(diff)) if kind == "L1" else np.sqrt(np.mean(diff**2))


def weak_error(phiY, exact_value):
    """|E[phi(Y_N)] - E[phi(X_T)]| with E[phi(Y_N)] estimated by the sample mean.
    Also returns the Monte Carlo standard error (1 sigma) of the estimate:
    if the error is below ~2*stat_err you are seeing MC noise, not the bias!"""
    phiY = np.asarray(phiY)
    return abs(phiY.mean() - exact_value), phiY.std(ddof=1) / np.sqrt(phiY.size)


def fit_rate(dts, errs):
    """Observed order p: least squares fit log(err) = p log(dt) + c."""
    p, _ = np.polyfit(np.log(dts), np.log(errs), 1)
    return p


def convergence_plot(dts, curves, ref_orders=(), filename=None, title=None,
                     ylabel="error", xlabel=r"$\Delta t$", stat_err=None):
    """Standard log-log plot.

    curves     : dict {label: array of errors (same length as dts)}
    ref_orders : e.g. (0.5, 1) -> dashed lines C dt^p anchored at the first curve
    stat_err   : optional dict {label: array of MC standard errors} -> error bars
    Prints and returns the fitted rates.
    """
    dts = np.asarray(dts)
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    rates = {}
    markers = "os^dvx*+"
    for k, (lab, e) in enumerate(curves.items()):
        e = np.asarray(e)
        rates[lab] = fit_rate(dts, e)
        if stat_err is not None and lab in stat_err:
            ax.errorbar(dts, e, yerr=2 * np.asarray(stat_err[lab]), fmt=markers[k % 8] + "-",
                        capsize=3, label=f"{lab} (rate {rates[lab]:.2f})")
        else:
            ax.loglog(dts, e, markers[k % 8] + "-", label=f"{lab} (rate {rates[lab]:.2f})")
    styles = ["k--", "k:", "k-."]
    for j, p in enumerate(ref_orders):
        # anchor the reference line to the curve whose observed rate is closest to p
        lab = min(rates, key=lambda l: abs(rates[l] - p))
        anchor = np.asarray(curves[lab])
        ax.loglog(dts, 1.3 * anchor[0] * (dts / dts[0]) ** p, styles[j % 3], lw=1,
                  label=rf"$\Delta t^{{{p:g}}}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    if filename:
        os.makedirs(os.path.dirname(filename) or ".", exist_ok=True)
        fig.savefig(filename, dpi=150)
    plt.close(fig)
    for lab, p in rates.items():
        print(f"  observed rate {lab:>28s}: {p:.3f}")
    return rates


def print_table(dts, curves, xname="dt"):
    """Print dt | error(s) table (handy to paste into the PDF of the test)."""
    labs = list(curves)
    print("  " + f"{xname:>10s}" + "".join(f"{l:>16s}" for l in labs))
    for i, dt in enumerate(dts):
        print("  " + f"{dt:10.3e}" + "".join(f"{curves[l][i]:16.4e}" for l in labs))

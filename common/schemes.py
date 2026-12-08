"""
One-step schemes for SCALAR SDEs   dX = f(X) dt + g(X) dW   (vectorised over M paths).

Every function takes the current state X (array of shape (M,)) and returns X_{n+1}.
Use `simulate(step, X0, dW, dt, ...)` to run a scheme over a whole grid.

If drift/diffusion depend on time, pass functions of (t, x) and use the *_t variants
or simply close over t with a lambda.
"""
import numpy as np


# ----------------------------------------------------------------- strong schemes
def em_step(X, dW, dt, f, g):
    """Euler-Maruyama: strong 1/2 (1 with additive noise), weak 1."""
    return X + f(X) * dt + g(X) * dW


def milstein_step(X, dW, dt, f, g, dg):
    """Milstein (1 noise): + 1/2 g g' (dW^2 - dt).  Strong order 1, weak order 1."""
    return X + f(X) * dt + g(X) * dW + 0.5 * g(X) * dg(X) * (dW**2 - dt)


def milstein_df_step(X, dW, dt, f, g, support="hat"):
    """Derivative-free Milstein: g'(X) ~ (g(Z) - g(X)) / (g(X) sqrt(dt)).
    support='hat'   Z = X + f dt + g sqrt(dt)
    support='tilde' Z = X + g sqrt(dt)
    Strong order 1 (Lecture 9, Series 7 Ex. 2)."""
    sq = np.sqrt(dt)
    Z = X + g(X) * sq + (f(X) * dt if support == "hat" else 0.0)
    return X + f(X) * dt + g(X) * dW + (g(Z) - g(X)) / (2 * sq) * (dW**2 - dt)


def theta_linear_step(X, dW, dt, lam, mu, theta):
    """Stochastic theta-method for the linear test SDE dX = lam X dt + mu X dW:
        X_{n+1} = (1 + (1-theta) lam dt + mu dW) / (1 - theta lam dt) * X_n
    (drift implicit, diffusion explicit).  theta=0 EM, 1/2 trapezoidal, 1 backward Euler."""
    return (1 + (1 - theta) * lam * dt + mu * dW) / (1 - theta * lam * dt) * X


def theta_step(X, dW, dt, f, g, theta, df=None, newton_tol=1e-12, newton_maxit=50):
    """General stochastic theta-method (drift-implicit):
        X_{n+1} = X_n + [(1-theta) f(X_n) + theta f(X_{n+1})] dt + g(X_n) dW
    Implicit equation solved by Newton (needs df = f') or fixed-point iteration."""
    rhs = X + (1 - theta) * f(X) * dt + g(X) * dW
    if theta == 0:
        return rhs
    Y = rhs.copy()
    for _ in range(newton_maxit):
        F = Y - theta * dt * f(Y) - rhs
        if df is None:
            Ynew = rhs + theta * dt * f(Y)            # fixed point (needs L dt theta < 1)
        else:
            Ynew = Y - F / (1 - theta * dt * df(Y))   # Newton
        if np.max(np.abs(Ynew - Y)) < newton_tol:
            return Ynew
        Y = Ynew
    return Y


# ------------------------------------------------- schemes for non-Lipschitz drift
def tamed_em_step(X, dW, dt, f, g):
    """Tamed Euler (Hutzenthaler-Jentzen-Kloeden): drift f/(1 + dt|f|), bounded by 1/dt.
    Strong order 1/2 for superlinear, one-sided Lipschitz drift."""
    fx = f(X)
    return X + dt * fx / (1 + dt * np.abs(fx)) + g(X) * dW


def tamed_milstein_step(X, dW, dt, f, g, dg):
    """Tamed Milstein: tamed drift + Milstein correction. Strong order 1."""
    fx = f(X)
    return X + dt * fx / (1 + dt * np.abs(fx)) + g(X) * dW + 0.5 * g(X) * dg(X) * (dW**2 - dt)


# ----------------------------------------------------------------- weak schemes
def milstein_talay_step(X, dW, dt, f, g, df, d2f, dg, d2g, I10, I01):
    """Weak order 2 Talay-Milstein scheme (Lecture 13, Series 11 Ex. 3), scalar case:
        X + f h + g dW + g g' I(1,1) + (f f' + 1/2 f'' g^2) h^2/2
          + f' g I(1,0) + (g' f + 1/2 g'' g^2) I(0,1)
    with I(1,1) = (dW^2 - h)/2,  I(1,0) = int int dW ds,  I(0,1) = int int ds dW.
    Exact simulation:  I(1,0) = h dW/2 + sqrt(h^3/12) eta,  I(0,1) = h dW - I(1,0)."""
    fx, gx = f(X), g(X)
    I11 = 0.5 * (dW**2 - dt)
    return (X + fx * dt + gx * dW + gx * dg(X) * I11
            + (fx * df(X) + 0.5 * d2f(X) * gx**2) * dt**2 / 2
            + df(X) * gx * I10
            + (dg(X) * fx + 0.5 * d2g(X) * gx**2) * I01)


def weak2_derivative_free_step(X, chi, dt, f, g):
    """Derivative-free weak order 2 scheme (Lecture 13), scalar noise.
    chi must have the first 5 moments of N(0, dt), e.g. common.brownian.three_point."""
    sq = np.sqrt(dt)
    fx, gx = f(X), g(X)
    Z1 = X + fx * dt + gx * chi
    Zp = X + fx * dt + gx * sq
    Zm = X + fx * dt - gx * sq
    gp, gm = g(Zp), g(Zm)
    return (X + 0.5 * (f(Z1) + fx) * dt
            + 0.25 * (gp + gm + 2 * gx) * chi
            + 0.25 * (gp - gm) * (chi**2 - dt) / sq)


# ----------------------------------------------------------------- driver
def simulate(step, X0, dW, dt, *args, keep_path=False, **kwargs):
    """Run `step(X, dW[:, n], dt, *args, **kwargs)` for n = 0..N-1.

    X0 : scalar or array (M,)  (or (M, d) for vector problems if the step supports it)
    dW : (M, N) increments (Gaussian or discrete r.v. for weak schemes)
    Returns X_N (M,) or the whole path (M, N+1) if keep_path=True.
    """
    M, N = dW.shape[:2]
    X = np.array(X0, dtype=float)
    X = np.full(M, float(X0)) if X.ndim == 0 else X.copy()
    if keep_path:
        path = np.empty((M, N + 1) + X.shape[1:])
        path[:, 0] = X
    for n in range(N):
        X = step(X, dW[:, n], dt, *args, **kwargs)
        if keep_path:
            path[:, n + 1] = X
    return path if keep_path else X

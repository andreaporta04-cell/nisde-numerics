"""
Brownian increments and random variables used by the schemes.

Convention used everywhere in the repo:
    dW has shape (M, N): M independent paths (rows), N time steps (columns).
    dW[:, n] = W(t_{n+1}) - W(t_n).

KEY IDEA for strong convergence: all schemes (and the exact solution) must be
driven by the SAME Brownian path.  Generate dW on the finest grid, then build
coarser increments by summing consecutive fine increments (`coarsen`).
"""
import numpy as np


def increments(M, N, dt, rng, m=None):
    """Gaussian Brownian increments, shape (M, N) or (M, N, m) for an m-dim BM."""
    shape = (M, N) if m is None else (M, N, m)
    return np.sqrt(dt) * rng.standard_normal(shape)


def coarsen(dW, r):
    """Sum r consecutive fine increments -> increments on a grid r times coarser.

    dW: (M, N_fine[, m]) with N_fine divisible by r.
    Returns (M, N_fine // r[, m]).
    Example: dW on dt=2^-10, r=4 -> increments on dt=2^-8 of the SAME path.
    """
    M, N = dW.shape[:2]
    assert N % r == 0, "N_fine must be divisible by r"
    return dW.reshape(M, N // r, r, *dW.shape[2:]).sum(axis=2)


def paths(dW):
    """W at the grid points, shape (M, N+1), W[:, 0] = 0."""
    M = dW.shape[0]
    return np.concatenate([np.zeros((M, 1) + dW.shape[2:]), np.cumsum(dW, axis=1)], axis=1)


# ---------------------------------------------------------------------------
# Discrete random variables for WEAK schemes (Lectures 12-13)
# They only need to match the first moments of dW, not the distribution.
# ---------------------------------------------------------------------------
def two_point(shape, dt, rng):
    """P(xi = +sqrt(dt)) = P(xi = -sqrt(dt)) = 1/2.
    Matches E[xi]=0, E[xi^2]=dt, E[xi^3]=0, E[xi^4]=dt^2 -> enough for WEAK ORDER 1."""
    return np.sqrt(dt) * (2 * rng.integers(0, 2, size=shape) - 1)


def three_point(shape, dt, rng):
    """P(xi = +-sqrt(3 dt)) = 1/6, P(xi = 0) = 2/3.
    Matches the Gaussian moments up to order 5 (E[xi^4] = 3 dt^2) -> WEAK ORDER 2."""
    u = rng.integers(0, 6, size=shape)          # 0..5 uniform
    return np.sqrt(3 * dt) * ((u == 0).astype(float) - (u == 1).astype(float))


def ou_increments(h, M, n_steps, rng, a=1.0):
    """Jointly Gaussian (dW, J) on [t, t+h] with J = int_t^{t+h} e^{-a(t+h-s)} dW_s.

    Needed to simulate EXACTLY an OU process dX = -a X dt + ... on the same
    Brownian path used by a numerical scheme (Series 12, Ex. 3).
        Var(dW) = h,  Var(J) = (1 - e^{-2ah}) / (2a),  Cov(dW, J) = (1 - e^{-ah}) / a.
    Returns dW, J of shape (M, n_steps).
    """
    v11 = h
    v22 = (1 - np.exp(-2 * a * h)) / (2 * a)
    v12 = (1 - np.exp(-a * h)) / a
    L = np.linalg.cholesky(np.array([[v11, v12], [v12, v22]]))
    Z = rng.standard_normal((M, n_steps, 2))
    G = Z @ L.T
    return G[..., 0], G[..., 1]

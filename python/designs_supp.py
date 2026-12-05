"""Additional simulation designs (Supplementary Section S5).

grid_data   : number of affected components s x per-component jump m (in long-run s.d.),
              heterogeneous independent noise of Study 1.
hetero_data : strongly heterogeneous noise scales (log-uniform on [0.1, 10]); the changes occur
              only in components with small noise; independent or AR(1) noise.
crossdep_noise, crossdep_data : cross-sectionally dependent noise (Toeplitz, equicorrelation or
              three factors) with the change structure of Study 1.
Change points are the 1-based index of the first observation of each new segment, as elsewhere.
"""
import numpy as np


def cps_for(n):
    return [60, 115, 180] if n == 250 else [100, 200, 300, 400]


def study1_noise(rng, n, p):
    q = p // 3
    E = np.empty((n, p))
    E[:, :q] = rng.standard_normal((n, q))
    E[:, q:p - q] = 0.5 * rng.standard_normal((n, p - 2 * q))
    E[:, p - q:] = rng.uniform(-1, 1, (n, q))
    sd = np.ones(p)
    sd[q:p - q] = 0.5
    sd[p - q:] = 1 / np.sqrt(3)
    return E, sd


def add_changes(rng, X, cps, comp_sets, jump):
    """Mean shifts at each change point in the given components, with random signs."""
    for z, comps in zip(cps, comp_sets):
        sign = rng.choice([-1.0, 1.0], size=comps.size)
        X[z - 1:, comps] += sign * jump[comps]
    return X


def grid_data(rng, n, p, s, m):
    """Each change affects s components drawn at random (independently across change points),
    with jump m * sd in each of them."""
    E, sd = study1_noise(rng, n, p)
    cps = cps_for(n)
    comp_sets = [rng.choice(p, size=s, replace=False) for _ in cps]
    return add_changes(rng, E, cps, comp_sets, m * sd), cps


def hetero_data(rng, n, p, s, m, dep="iid", frac=0.2):
    """Noise scales sigma_l log-uniform on [0.1, 10]; each change affects s components drawn from
    the frac * p components with the smallest sigma_l, with jump m * tau_l (tau_l the long-run s.d.).
    s = 0 gives the null design."""
    sig = np.exp(rng.uniform(np.log(0.1), np.log(10), p))
    eta = rng.standard_normal((n + 1, p))
    if dep == "iid":
        E = eta[1:] * sig
        tau = sig
    else:  # AR(1) with phi ~ U[0.6, 0.9], started from the stationary distribution
        phi = rng.uniform(0.6, 0.9, p)
        E = np.empty((n, p))
        E[0] = eta[0] / np.sqrt(1 - phi ** 2)
        for t in range(1, n):
            E[t] = phi * E[t - 1] + eta[t]
        E *= sig
        tau = sig / (1 - phi)
    if s == 0:
        return E, []
    cps = cps_for(n)
    low = np.argsort(sig)[: int(frac * p)]
    comp_sets = [rng.choice(low, size=s, replace=False) for _ in cps]
    return add_changes(rng, E, cps, comp_sets, m * tau), cps


def crossdep_noise(rng, n, p, kind):
    """Cross-sectionally dependent noise with unit marginal variance, independent over time.
    kind: 'toep0.5', 'toep0.9' (corr rho^|i-j| across components), 'equi0.3' (equicorrelation 0.3),
    'factor3' (three common factors, loadings N(0,1), rescaled to unit variance)."""
    U = rng.standard_normal((n, p))
    if kind.startswith("toep"):
        rho = float(kind[4:])
        E = np.empty((n, p))
        E[:, 0] = U[:, 0]
        c = np.sqrt(1 - rho ** 2)
        for l in range(1, p):
            E[:, l] = rho * E[:, l - 1] + c * U[:, l]
        return E
    if kind.startswith("equi"):
        rho = float(kind[4:])
        f = rng.standard_normal((n, 1))
        return np.sqrt(rho) * f + np.sqrt(1 - rho) * U
    if kind == "factor3":
        F = rng.standard_normal((n, 3))
        lam = rng.standard_normal((3, p))
        return (F @ lam + U) / np.sqrt(1 + (lam ** 2).sum(axis=0))
    raise ValueError(kind)


def crossdep_data(rng, n, p, kind, m):
    """Study 1 change structure (z1: first five components; z2: Part 2; z3: Part 3; z4 (n = 500):
    the remaining components of Part 1) with jumps of m noise s.d.; m = 0 gives the null design."""
    E = crossdep_noise(rng, n, p, kind)
    if m == 0:
        return E, []
    q = p // 3
    cps = cps_for(n)
    sets = [np.arange(5), np.arange(q, p - q), np.arange(p - q, p)]
    if n == 500:
        sets.append(np.arange(5, q))
    for z, comps in zip(cps, sets):
        E[z - 1:, comps] -= m
    return E, cps

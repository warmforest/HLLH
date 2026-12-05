"""Building blocks of the designs of Section 6 (heterogeneous panels; used by designs_sec6.py).

panel_noise : component scales log-uniform on [0.1, 10]; innovations N(0,1), scaled t_5 or
              scaled U(-sqrt3, sqrt3) (one third each); dep = 'iid' or 'ar' (AR(1), phi_l ~ U[0, 0.8]).
bump_data   : transient changes (block E5).
"""
import numpy as np


def panel_noise(rng, n, p, dep):
    """dep in {'iid', 'ar'}; a trailing 'G' ('iidG', 'arG') gives Gaussian innovations throughout."""
    sig = np.exp(rng.uniform(np.log(0.1), np.log(10), p))
    q = p // 3
    eta = np.empty((n, p))
    if dep.endswith("G"):
        eta[:] = rng.standard_normal((n, p))
        dep = dep[:-1]
    else:
        eta[:, :q] = rng.standard_normal((n, q))
        eta[:, q:2 * q] = rng.standard_t(5, (n, q)) / np.sqrt(5 / 3)
        eta[:, 2 * q:] = rng.uniform(-np.sqrt(3), np.sqrt(3), (n, p - 2 * q))
    if dep == "iid":
        return eta * sig, sig
    phi = rng.uniform(0, 0.8, p)
    E = np.empty((n, p))
    E[0] = eta[0] / np.sqrt(1 - phi ** 2)
    for t in range(1, n):
        E[t] = phi * E[t - 1] + eta[t]
    return E * sig, sig / (1 - phi)


def bump_data(rng, n, p, dep, s, m, nb=3):
    """Transient changes: nb bumps of equal length, each in its own random set of s components,
    with jump +-m tau_l at the start and back at the end.  With n = 700 and nb = 3 the bumps are
    [100, 200), [300, 400), [500, 600) (0-based), so that all spacings are 100 > 2 alpha_n = 94."""
    E, tau = panel_noise(rng, n, p, dep)
    L = n // (2 * nb + 1)
    starts = [L * (2 * k + 1) for k in range(nb)]
    cps = []
    for a0 in starts:
        comps = rng.choice(p, size=s, replace=False)
        jump = rng.choice([-1.0, 1.0], size=s) * m * tau[comps]
        E[a0:a0 + L, comps] += jump
        cps += [a0 + 1, a0 + L + 1]
    return E, cps

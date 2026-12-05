"""Long-run scale used by HLLH (two-step residual method; Section 3.4 and Section S2 of the
Supplementary Material).

For lag h, m_h = quantile_q{(X_{t+h} - X_t)^2} / quantile_q(chi2_1) estimates Var(X_{t+h} - X_t) = 2(gamma_0 - gamma_h)
(exact for Gaussian errors); using a low quantile (q = 0.25) makes it insensitive to the
O(K h) differences that straddle a change point.  These estimates give the pilot scale; the final
scale is a Bartlett estimate from the residuals after a first pass.
"""
import numpy as np

from scipy.stats import chi2


def lag_msd(X, h, q=0.25):
    """m_h for every column of X (n x p): the q-quantile of the squared lag-h differences divided
    by the q-quantile of chi-square(1). Mean shifts can only enlarge squared differences, so a
    lower quantile tolerates a larger fraction of contaminated pairs than the median."""
    d = X[h:] - X[:-h]
    return np.quantile(d * d, q, axis=0) / chi2.ppf(q, 1)


def diff_autocorr(X, clip=4.0):
    """Lag-1 autocorrelation of the first differences, after winsorizing them at `clip` robust
    standard deviations so that the few differences containing a mean shift have little effect.
    Equals -0.5 for uncorrelated errors and is larger under positive serial dependence."""
    d = np.diff(X, axis=0)
    med = np.median(d, axis=0)
    s = np.median(np.abs(d - med), axis=0) / 0.6745
    d = np.clip(d - med, -clip * s, clip * s)
    return np.sum(d[1:] * d[:-1], axis=0) / np.sum(d * d, axis=0)


def lrv_auto(X, a):
    """Pilot long-run variance with an automatic (Andrews 1991, AR(1) plug-in) Bartlett bandwidth.

    The AR(1) coefficient is phi = 1 + 2 rho, rho the lag-1 autocorrelation of the first
    differences (diff_autocorr).  The bandwidth is H = 1.1447 (A n)^{1/3} with
    A = 4 phi^2 / ((1 - phi)^2 (1 + phi)^2), capped at alpha_n / 2; gamma_0 is estimated at lag
    L = max(1, 2H), and gamma_0 - gamma_h from a low quantile of the squared lag-h differences
    (lag_msd), which is insensitive to the component's own mean shifts.  For uncorrelated errors
    phi ~ 0, H = 0 and the estimate reduces to a difference-based variance.  Returns (tau2, H).
    """
    n, p = X.shape
    hmax = max(1, a)
    phi = np.clip(1 + 2 * diff_autocorr(X), 0.0, 0.97)
    A = 4 * phi ** 2 / ((1 - phi) ** 2 * (1 + phi) ** 2)
    H = np.minimum(np.floor(1.1447 * (A * n) ** (1 / 3)), hmax // 2).astype(int)
    L = np.maximum(1, 2 * H)
    # G[h-1, l] = estimate of gamma_0 - gamma_h for component l; it is needed only for h <= H_l,
    # h = L_l and h = 1, so each lag is computed on the components that use it.
    G = np.zeros((hmax, p))
    for h in range(1, int(L.max()) + 1):
        cols = np.flatnonzero((h <= H) | (h == L) | (h == 1))
        if cols.size == 0:
            continue
        G[h - 1, cols] = 0.5 * lag_msd(X[:, cols], h)
    g0 = G[L - 1, np.arange(p)]
    hs = np.arange(1, hmax + 1)[:, None]
    W = np.where(hs <= H[None, :], 1 - hs / (H[None, :] + 1), 0.0)
    tau2 = g0 + 2 * np.sum(W * (g0[None, :] - G), axis=0)
    return np.maximum(tau2, G[0]), H


def andrews_lrv(R, a):
    """Classical Bartlett long-run variance of mean-zero residuals R (n x p), with the Andrews (1991)
    AR(1) plug-in bandwidth H = 1.1447 (A n)^{1/3}, A = 4 phi^2 / ((1-phi)^2 (1+phi)^2), capped at a/2.
    For uncorrelated residuals phi ~ 0 and H ~ 0, so the estimate is the ordinary variance."""
    n, p = R.shape
    g = lambda h: np.sum(R[h:] * R[:n - h], axis=0) / n
    g0 = g(0)
    phi = np.clip(g(1) / g0, 0.0, 0.97)
    A = 4 * phi ** 2 / ((1 - phi) ** 2 * (1 + phi) ** 2)
    H = np.minimum(np.floor(1.1447 * (A * n) ** (1 / 3)), a // 2).astype(int)
    tau2 = g0.copy()
    for h in range(1, int(H.max()) + 1 if H.size else 1):
        w = np.where(h <= H, 1 - h / (H + 1), 0.0)
        tau2 += 2 * w * g(h)
    return np.maximum(tau2, 1e-12), H


def residuals_from_cps(X, cps_list):
    """Subtract segment means given 0-based change point lists (first index of each new segment)."""
    R = np.empty_like(X)
    n = X.shape[0]
    for l, cps in enumerate(cps_list):
        b = [0] + [int(c) for c in cps if 0 < c < n] + [n]
        for s, e in zip(b[:-1], b[1:]):
            R[s:e, l] = X[s:e, l] - X[s:e, l].mean()
    return R


def residual_scale(X, a, first_pass):
    """Two-pass long-run scale without a test for serial dependence.

    first_pass(X, scale) must return 0-based change point lists for every column, given a vector of
    noise scales. Pass 1 uses the automatic-bandwidth long-run s.d. computed from low quantiles of
    the squared lag differences (insensitive to the component's own mean shifts), truncated to
    [sigma_hat^2, 1e4 sigma_hat^2] as in Section S2 of the Supplementary Material; the residuals
    after removing the pass-1 segment means are then used in a classical Bartlett estimator with the
    Andrews (1991) bandwidth, which is close to zero for uncorrelated errors.
    """
    n = X.shape[0]
    m2 = (n // 2) * 2
    s2 = np.sum((X[0:m2:2] - X[1:m2:2]) ** 2, axis=0) / n  # difference-based sigma_hat^2
    pilot2 = np.minimum(np.maximum(lrv_auto(X, a)[0], s2), 1e4 * s2)
    R = residuals_from_cps(X, first_pass(X, np.sqrt(pilot2)))
    return np.sqrt(andrews_lrv(R, a)[0])

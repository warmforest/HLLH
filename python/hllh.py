"""Reference implementation of HLLH (IDEA, HbAG and the second stage) as described in the paper.

Conventions follow Section 2 of the paper: indices are 1-based in the paper and 0-based here;
a change point z is the first time point of the new segment, and IDEA returns i* + alpha_n.

This file is a reference for the algorithms in the paper (Algorithms 1-4). The
simulation results in the paper were produced with the R implementation R/hllh.R.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lrv import residual_scale  # noqa: E402


def mosum(x, a):
    """D(i) = mean(x[i:i+a]) - mean(x[i+a:i+2a]) for i = 0, ..., n-2a."""
    c = np.concatenate([[0.0], np.cumsum(x)])
    i = np.arange(len(x) - 2 * a + 1)
    return ((c[i + a] - c[i]) - (c[i + 2 * a] - c[i + a])) / a


def sigma_hat(x):
    """Difference-based estimator: sqrt( n^{-1} sum_{i<=n/2} (X_{2i-1} - X_{2i})^2 )."""
    n = len(x)
    m = n // 2
    d = x[0:2 * m:2] - x[1:2 * m:2]
    return np.sqrt(np.sum(d ** 2) / n)


def ridge_ratio(x, a, c1, scale_value=None):
    """Return |D(i)| (i = 0..n-2a) and T(i) (i = 0..n-3a) for truncation level c1 (original scale)."""
    n = len(x)
    D = np.abs(mosum(x, a))
    s = (sigma_hat(x) if scale_value is None else scale_value) / np.sqrt(n)
    m = len(D) - a
    c = np.where(D[:m] > c1, s, n * s)
    T = (D[a:a + m] + c) / (D[:m] + c)
    return D, T


def hbag(estimates, a, tau=2, h=None, radius=1.8):
    """Algorithm 3 (HbAG) with count threshold tau and window h = floor(a/4).

    `estimates` is a list (over components) of lists of locations.
    """
    h = a // 4 if h is None else h
    pooled = np.asarray([z for est in estimates for z in est], dtype=float)
    rem = pooled.copy()
    centres = []
    while rem.size:
        cnt = (np.abs(rem[:, None] - rem[None, :]) <= h).sum(axis=1)
        j = np.lexsort((rem, -cnt))[0]  # largest count, ties: smallest location
        if cnt[j] < tau:
            break
        centres.append(float(rem[j]))
        rem = rem[np.abs(rem - rem[j]) > radius * a]
    zbar = [float(pooled[np.abs(pooled - zc) <= a].mean()) for zc in centres]
    return sorted(zbar), sorted(centres)


def idea_with_scale(x, a, sv, d=0.4, kappa=2.0, logterm=None):
    """Algorithm 1 (IDEA) for one component with noise scale sv. Returns sorted change point
    estimates (0-based first index of the new segment)."""
    L = np.log(len(x)) if logterm is None else logterm
    D, T = ridge_ratio(x, a, kappa * sv * np.sqrt(L / a), sv)
    cand = np.flatnonzero(T < d)
    order = cand[np.lexsort((cand, -D[cand]))]
    alive = np.zeros(len(D), dtype=bool)
    alive[cand] = True
    est = []
    for i in order:
        if not alive[i]:
            continue
        est.append(int(i + a))
        alive[max(0, i - a):i + a + 1] = False
    return sorted(est)


# ----------------------------------------------------------------------------------------------
# Vectorized first-stage pass (identical output to idea_with_scale applied column by column)
# ----------------------------------------------------------------------------------------------
def idea_matrix(X, a, sc, d=0.4, kappa=2.0, logterm=None):
    n, p = X.shape
    Cs = np.vstack([np.zeros((1, p)), np.cumsum(X, axis=0)])
    i = np.arange(n - 2 * a + 1)
    D = np.abs(((Cs[i + a] - Cs[i]) - (Cs[i + 2 * a] - Cs[i + a])) / a)
    s = sc / np.sqrt(n)
    c1 = kappa * sc * np.sqrt((np.log(n) if logterm is None else logterm) / a)
    m = D.shape[0] - a
    ridge = np.where(D[:m] > c1, s, n * s)
    T = (D[a:a + m] + ridge) / (D[:m] + ridge)
    alive = np.zeros_like(D, dtype=bool)
    alive[:m] = T < d
    rows = np.arange(D.shape[0])[:, None]
    est = [[] for _ in range(p)]
    while True:
        Dm = np.where(alive, D, -np.inf)
        j = np.argmax(Dm, axis=0)
        ok = np.isfinite(Dm[j, np.arange(p)])
        if not ok.any():
            break
        cols = np.flatnonzero(ok)
        for c in cols:
            est[c].append(int(j[c] + a))
        alive[:, cols] &= ~(np.abs(rows - j[cols][None, :]) <= a)
    return [sorted(e) for e in est]


def residuals_from_estimates(X, est):
    """Subtract, in every component, the segment means given its change-point estimates."""
    R = np.empty_like(X, dtype=float)
    n = X.shape[0]
    for l, cps in enumerate(est):
        b = [0] + [int(c) for c in cps if 0 < c < n] + [n]
        for s0, e0 in zip(b[:-1], b[1:]):
            R[s0:e0, l] = X[s0:e0, l] - X[s0:e0, l].mean()
    return R


# ----------------------------------------------------------------------------------------------
# Second stage: AR-sieve permutation calibration and step-down test
# ----------------------------------------------------------------------------------------------
def ar_sieve(R, kmax=12):
    """Per-column AR coefficients (padded to kmax), order <= kmax by AIC, Levinson-Durbin.
    |reflection coefficients| < 1, so every fitted filter is stationary."""
    n, p = R.shape
    Rc = R - R.mean(axis=0)
    g = np.empty((kmax + 1, p))
    for j in range(kmax + 1):
        g[j] = np.mean(Rc[j:] * Rc[:n - j], axis=0)
    v = np.maximum(g[0], 1e-12)
    phi = np.zeros((kmax, p))
    best = np.zeros((kmax, p))
    aic_best = n * np.log(v)
    for k in range(1, kmax + 1):
        acc = g[1].copy() if k == 1 else g[k] - np.sum(phi[:k - 1] * g[k - 1:0:-1][:k - 1], axis=0)
        refl = np.clip(acc / v, -0.99, 0.99)
        new = phi.copy()
        new[k - 1] = refl
        if k > 1:
            new[:k - 1] = phi[:k - 1] - refl * phi[k - 2::-1][:k - 1]
        phi = new
        v = v * (1 - refl ** 2)
        aic = n * np.log(np.maximum(v, 1e-12)) + 2 * k
        better = aic < aic_best
        best[:, better] = phi[:, better]
        aic_best = np.where(better, aic, aic_best)
    return best


def _innovations(R, phi):
    k = phi.shape[0]
    Rc = R - R.mean(axis=0)
    e = Rc[k:].copy()
    for j in range(1, k + 1):
        e -= phi[j - 1] * Rc[k - j:R.shape[0] - j]
    return e - e.mean(axis=0)


def _rebuild(e_perm, phi, n):
    """AR filter applied to the permuted innovations repeated twice; the last n values are kept,
    so that no innovation row appears twice within n - k time points."""
    k = phi.shape[0]
    ee = np.vstack([e_perm, e_perm])
    y = np.zeros((ee.shape[0] + k, ee.shape[1]))
    for t in range(ee.shape[0]):
        acc = ee[t].copy()
        for j in range(1, k + 1):
            acc += phi[j - 1] * y[k + t - j]
        y[k + t] = acc
    return y[-n:]


def window_counts(estimates, n, h):
    """N(t) = number of pooled estimates in [t - h, t + h], t = 0, ..., n - 1."""
    pts = np.concatenate([np.asarray(e, float) for e in estimates]) if len(estimates) else np.array([])
    c = np.bincount(np.clip(np.round(pts).astype(int), 0, n - 1), minlength=n) if pts.size else np.zeros(n, int)
    cs = np.concatenate([[0], np.cumsum(c)])
    t = np.arange(n)
    return cs[np.clip(t + h + 1, 0, n)] - cs[np.clip(t - h, 0, n)]


def sieve_window_counts(R, a, sc, B=100, kmax=12, d=0.4, kappa=2.0, seed=0):
    """Window counts (and presence of estimates) of the liberal pass on B sieve-permutation
    resamples of the residuals R."""
    rng = np.random.default_rng(seed)
    n = R.shape[0]
    h = a // 4
    phi = ar_sieve(R, kmax) if kmax > 0 else np.zeros((0, R.shape[1]))
    e = _innovations(R, phi) if kmax > 0 else R - R.mean(axis=0)
    W = np.empty((B, n))
    P = np.zeros((B, n), bool)
    for b in range(B):
        perm = e[rng.permutation(e.shape[0])]
        y = _rebuild(perm, phi, n) if kmax > 0 else perm
        est = idea_matrix(y, a, sc, d, kappa, np.log(n))
        W[b] = window_counts(est, n, h)
        pts = np.concatenate([np.asarray(x, int) for x in est]) if any(len(x) for x in est) else np.array([], int)
        P[b, np.clip(pts, 0, n - 1)] = True
    return W, P


def stepdown_permutation(lib, a, n, strict, W, level=0.05, radius=1.8, max_iter=50):
    """Step-down test on the pooled liberal estimates with resampled window counts W.

    W is the pair (counts, presence) returned by sieve_window_counts: counts[b, t] is the number of
    pooled estimates of resample b in [t - h, t + h], presence[b, t] whether resample b has an
    estimate at t.  E starts as the first-stage change points; U is the set of t in [a, n - a]
    farther than a from E.  The statistic is the largest window count centred at an estimate in U
    (as in HbAG).  The maximizing estimate t* is accepted if its count is >= 2 and its Monte Carlo
    permutation p-value (1 + #{b: statistic of resample b >= observed}) / (B + 1) is at most
    `level`; t* is then added to E.  Returns (averaged locations of the accepted clusters, p-values)."""
    W, Wpts = W
    h = a // 4
    pooled = np.concatenate([np.asarray(e, float) for e in lib]) if len(lib) else np.array([])
    if pooled.size == 0:
        return [], []
    rem = np.sort(pooled)
    E = list(strict)
    for s0 in E:
        rem = rem[np.abs(rem - s0) > radius * a]
    t = np.arange(n)
    B = W.shape[0]
    cent, pvals = [], []
    for _ in range(max_iter):
        if rem.size == 0:
            break
        U = (t >= a) & (t <= n - a)
        for s0 in E:
            U &= np.abs(t - s0) > a
        if not U.any():
            break
        M = np.where(Wpts[:, U], W[:, U], 0).max(axis=1)
        present = np.zeros(n, bool)
        present[np.clip(np.round(rem).astype(int), 0, n - 1)] = True
        obs = np.where(U & present, window_counts([rem], n, h), -1)
        k = int(np.argmax(obs))
        pv = (1 + np.sum(M >= obs[k])) / (B + 1)
        pvals.append(float(pv))
        if obs[k] < 2 or pv > level:
            break
        cent.append(k)
        E.append(k)
        rem = rem[np.abs(rem - k) > radius * a]
    zbar = sorted(float(pooled[np.abs(pooled - c) <= a].mean()) for c in cent)
    return zbar, pvals


def hllh(X, a=None, d=0.4, kappa=2.0, tau=2, second_stage=True, level=0.05, B=100, kmax=12,
         resid="liberal", seed=0):
    """Full procedure for an n x p data matrix X. Returns (zbar, first-stage component estimates).

    Noise scales: two-step residual-based long-run scale (lrv.residual_scale).
    First stage: IDEA with truncation kappa * tau_l * sqrt(log(np) / a) in every component and HbAG
    with threshold tau (Algorithms 1-3).
    Second stage (Algorithm 4): the liberal pass (log n in place of log(np)); residuals given the
    liberal (resid="liberal") or first-stage ("first") component estimates; AR(k <= kmax) sieve
    fitted to every residual series; B resamples that permute the rows of the innovation matrix and
    rebuild the series; step-down permutation test at `level` on the window counts of the pooled
    liberal estimates (stepdown_permutation).  kmax = 0 gives the plain row permutation of the
    residuals covered by Theorem 7.  second_stage=False returns the first stage only."""
    n, p = X.shape
    if a is None:
        a = int(np.floor(0.7 * np.sqrt(n * np.log(n))))
    L = np.log(n * p)
    first = lambda Y, sc: [idea_with_scale(Y[:, l], a, sc[l], d, kappa, L) for l in range(Y.shape[1])]
    sc = residual_scale(X, a, first)
    comp = [idea_with_scale(X[:, l], a, sc[l], d, kappa, L) for l in range(p)]
    zbar, _ = hbag(comp, a, tau)
    if not second_stage:
        return zbar, comp
    lib = idea_matrix(X, a, sc, d, kappa, np.log(n))
    R = residuals_from_estimates(X, lib if resid == "liberal" else comp)
    W = sieve_window_counts(R, a, sc, B=B, kmax=kmax, d=d, kappa=kappa, seed=seed)
    extra, _ = stepdown_permutation(lib, a, n, zbar, W, level=level)
    extra = [z for z in extra if all(abs(z - s0) > a for s0 in zbar)]
    return sorted(zbar + extra), comp

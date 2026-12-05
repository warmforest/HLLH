"""Studies 1-3 of Supplementary Section S5.1: data generation and evaluation measures.

Conventions (Section S5.1): for n = 500 the change points are 100, 200, 300, 400, the first three
with the same coordinate patterns as z1, z2, z3 for n = 250; a change point is the first
observation of the new segment (1-based).
R/gen_designs.R and R/metrics.R are line-by-line translations of these functions;
python/check_generators.py and R/check_generators.R compare the generators.
"""
import numpy as np


# ---------------------------------------------------------------- data generation


def parts(p):
    q = p // 3
    return np.arange(q), np.arange(q, p - q), np.arange(p - q, p)


def noise(rng, n, p, study, dep):
    P1, P2, P3 = parts(p)
    eta = np.empty((n + 1, p))
    sd1 = 1.0 if study == 1 else 2.0
    if study == 3:
        eta[:] = rng.standard_normal((n + 1, p))
    else:
        eta[:, P1] = sd1 * rng.standard_normal((n + 1, P1.size))
        eta[:, P2] = 0.5 * rng.standard_normal((n + 1, P2.size))
        eta[:, P3] = rng.uniform(-1, 1, (n + 1, P3.size))
    if dep == "iid":
        return eta[1:]
    coef = rng.uniform(0.6, 0.9, p)
    if dep == "ma1":
        return eta[1:] + coef * eta[:-1]
    e = np.empty((n, p))  # AR(1), started from the stationary distribution
    e[0] = eta[0] / np.sqrt(1 - coef ** 2)
    for t in range(1, n):
        e[t] = coef * e[t - 1] + eta[t]
    return e


def mean_matrix(n, p, study, case, mult=None):
    """Return the n x p mean matrix and the list of change points (1-based first index of new segment)."""
    P1, P2, P3 = parts(p)
    cps = [60, 115, 180] if n == 250 else [100, 200, 300, 400]
    mu = np.full((n, p), 0.1)
    z = [c - 1 for c in cps]  # 0-based row index of the first new observation
    if study == 1:
        sig = np.ones(p)
        sig[P2] = 0.5
        sig[P3] = 1 / np.sqrt(3)
        jump = 0.2 * np.ones(p) if mult is None else mult * sig
        mu[z[0]:, P1[:5]] -= jump[P1[:5]]
        mu[z[1]:, P2] -= jump[P2]
        mu[z[2]:, P3] -= jump[P3]
        if n == 500:
            mu[z[3]:, P1[5:]] -= jump[P1[5:]]
    else:
        mu[:, P1] = 1.0
        if case == "sparse":
            mu[z[0]:, P1[:5]] = -1.0
            mu[z[1]:, P2[:5]] = -0.1
            mu[z[2]:, P3[:5]] = -0.1
            if n == 500:
                mu[z[3]:, P1[5:]] = -1.0
                mu[z[3]:, P3[:5]] = 0.1
        else:
            mu[z[0]:, P1] = -1.0
            mu[z[1]:, :] = -0.1
            mu[z[2]:, P2] = 0.1
            if n == 500:
                mu[z[3]:, :] = -0.1
    return mu, cps


def dependent_study1(rng, n, p, dep, mult):
    """Study 1 mean structure, jumps mult * long-run s.d., AR(1)/MA(1) noise with N(0,1) innovations."""
    coef = rng.uniform(0.6, 0.9, p)
    eta = rng.standard_normal((n + 1, p))
    if dep == "ar1":
        E = np.empty((n, p))
        E[0] = eta[0] / np.sqrt(1 - coef ** 2)
        for t in range(1, n):
            E[t] = coef * E[t - 1] + eta[t]
        tau = 1 / (1 - coef)
    else:
        E = eta[1:] + coef * eta[:-1]
        tau = 1 + coef
    P1, P2, P3 = parts(p)
    cps = [60, 115, 180] if n == 250 else [100, 200, 300, 400]
    z = [c - 1 for c in cps]
    mu = np.zeros((n, p))
    mu[z[0]:, P1[:5]] -= mult * tau[P1[:5]]
    mu[z[1]:, P2] -= mult * tau[P2]
    mu[z[2]:, P3] -= mult * tau[P3]
    if n == 500:
        mu[z[3]:, P1[5:]] -= mult * tau[P1[5:]]
    return mu + E, cps


# ---------------------------------------------------------------- evaluation measures


def rand_index(n, cps_true, cps_est):
    def labels(c):
        lab = np.zeros(n, dtype=int)
        for z in sorted(c):
            lab[int(round(z)) - 1:] += 1
        return lab
    a, b = labels(cps_true), labels(cps_est)
    tab = np.zeros((a.max() + 1, b.max() + 1))
    np.add.at(tab, (a, b), 1)
    comb = lambda x: (x * (x - 1) / 2).sum()
    tot = n * (n - 1) / 2
    agree = tot + 2 * comb(tab) - comb(tab.sum(1)) - comb(tab.sum(0))
    return agree / tot


def evaluate(n, cps, est, tol):
    K, Kh = len(cps), len(est)
    det = [any(abs(e - z) <= tol for e in est) for z in cps]
    err = [min(abs(e - z) for e in est) if est else np.nan for z in cps]
    spurious = sum(min(abs(e - z) for z in cps) > tol for e in est)
    return dict(Khat=Kh, diff=Kh - K, RI=rand_index(n, cps, est), det=det, err=err, spurious=spurious)


def summarize(st, res, a, tol):
    K = len(res[0]["det"])
    diffs = np.array([r["diff"] for r in res])
    row = dict(study=st["study"], noise=st["dep"], case=st["case"], n=st["n"], p=st["p"],
               alpha=a, tol=tol, K=K, reps=len(res), mean_Khat=np.mean([r["Khat"] for r in res]),
               MSE=np.mean(diffs ** 2), RI=np.mean([r["RI"] for r in res]))
    for v, lab in [(-3, "le-3"), (-2, "-2"), (-1, "-1"), (0, "0"), (1, "+1"), (2, "+2"), (3, "ge+3")]:
        row["n_" + lab] = int(np.sum(diffs <= -3)) if v == -3 else int(np.sum(diffs >= 3)) if v == 3 else int(np.sum(diffs == v))
    for k in range(K):
        row[f"det_z{k+1}"] = np.mean([r["det"][k] for r in res])
        e = [r["err"][k] for r in res if r["det"][k]]
        row[f"mae_z{k+1}"] = np.mean(e) if e else np.nan
    row["spurious_per_rep"] = np.mean([r["spurious"] for r in res])
    return row

"""Reference outputs of the Python implementation (python/hllh.py) for the check of the R port
(R/hllh.R, verify/verify_hllh.R).  Writes verify/case<k>_*.csv,
verify/case<k>_meta.json and verify/cases.csv.  The permutations of the second
pass are the ones python/hllh.sieve_window_counts draws with default_rng(seed); they are written
out so that R can use exactly the same ones.
The EEG case uses data/eeg/chb01_03.edf if it has been downloaded (data/eeg/download_eeg.sh) and
otherwise the stored features verify/eeg_features_chb01_03.csv.
Usage (from the repository directory): python3 python/make_reference.py"""
import csv, json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hllh as H, designs_sec6 as DS

OUT = "verify"
CASES = [  # name, noise, n, p, s, m, kmax, resid
    ("iid_sparse", "G-iid", 250, 40, 5, 2.0, 12, "liberal"),
    ("ar_denseweak", "G-ar", 500, 60, 20, 0.5, 12, "liberal"),
    ("t3_null", "t3", 250, 40, 0, 0.0, 12, "liberal"),
    ("equi_moderate", "equi0.3", 500, 60, 20, 1.0, 12, "liberal"),
    ("mixed_denseweak", "mixed-ar", 500, 60, 30, 0.6, 12, "liberal"),
    ("iid_denseweak_plain", "G-iid", 500, 60, 40, 0.6, 0, "first"),
    ("iid_denseweak", "G-iid", 500, 60, 40, 0.6, 12, "liberal"),
]


def run(X, kmax, resid, seed, B=100, a=None):
    n, p = X.shape
    if a is None:
        a = int(np.floor(0.7 * np.sqrt(n * np.log(n))))
    L = np.log(n * p)
    first = lambda Y, s: [H.idea_with_scale(Y[:, l], a, s[l], 0.4, 2.0, L) for l in range(Y.shape[1])]
    sc = H.residual_scale(X, a, first)
    comp = H.idea_matrix(X, a, sc, logterm=L)
    z1, _ = H.hbag(comp, a, 2)
    lib = H.idea_matrix(X, a, sc, logterm=np.log(n))
    R = H.residuals_from_estimates(X, lib if resid == "liberal" else comp)
    # permutations exactly as in H.sieve_window_counts
    ne = n - kmax if kmax > 0 else n
    rng = np.random.default_rng(seed)
    perms = np.array([rng.permutation(ne) for _ in range(B)])
    W = H.sieve_window_counts(R, a, sc, B=B, kmax=kmax, seed=seed)
    extra, pv = H.stepdown_permutation(lib, a, n, z1, W, level=0.05)
    extra = [z for z in extra if all(abs(z - s0) > a for s0 in z1)]
    phi = H.ar_sieve(R, kmax) if kmax > 0 else np.zeros((0, p))
    return dict(a=a, sc=sc, comp=comp, z1=z1, lib=lib, R=R, perms=perms, W=W[0], P=W[1].astype(int),
                phi=phi, pvals=pv, full=sorted(z1 + extra))


def longlist(est):
    return pd.DataFrame([(l + 1, e) for l, es in enumerate(est) for e in es], columns=["col", "est0"])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    cases = list(CASES)
    summary = []
    extra = [("djia_abs", None, 0, 0, 0, 0, 12, "liberal"), ("mit_upper", None, 0, 0, 0, 0, 12, "liberal"),
             ("eeg_chb01_03", None, 0, 0, 0, 0, 12, "liberal")]
    for k, (name, noise, n, p, s, m, kmax, resid) in enumerate(cases + extra):
        a_fixed = None
        if name == "mit_upper":
            # MIT daily networks: upper triangle (i < j, row-major order), constant columns removed
            A = np.load("data/mit/mit_daily.npz", allow_pickle=False)["adjacency"].astype(float)
            iu = np.triu_indices(93, 1); X = A[:, iu[0], iu[1]]; X = X[:, X.std(axis=0) > 0]
        elif name == "eeg_chb01_03":
            a_fixed = 10
            if os.path.exists("data/eeg/chb01_03.edf"):
                from features import eeg_features
                X, _ = eeg_features("data/eeg/chb01_03.edf")
                np.savetxt(f"{OUT}/eeg_features_chb01_03.csv", X, delimiter=",", fmt="%.17g")
            else:  # recording not downloaded: use the stored features (written with 17 significant digits)
                print("data/eeg/chb01_03.edf not found: using verify/eeg_features_chb01_03.csv", flush=True)
                X = np.loadtxt(f"{OUT}/eeg_features_chb01_03.csv", delimiter=",")
        elif name == "djia_abs":
            d = pd.read_csv("data/DJIA_weekly.csv")
            t = pd.to_datetime(d.iloc[:, 0]); d = d.iloc[np.argsort(t.values, kind="stable")]
            X = np.abs(d.iloc[:, 1:].values.astype(float))
        else:
            X, cps, _ = DS.gen_new(np.random.default_rng([71, k]), n, p, noise, s, m)
        r = run(X, kmax, resid, seed=k, a=a_fixed)
        pre = f"{OUT}/case{k}_"
        np.savetxt(pre + "X.csv", X, delimiter=",", fmt="%.17g")
        np.savetxt(pre + "perms.csv", r["perms"], delimiter=",", fmt="%d")
        np.savetxt(pre + "sc.csv", r["sc"], delimiter=",", fmt="%.17g")
        np.savetxt(pre + "R.csv", r["R"], delimiter=",", fmt="%.17g")
        np.savetxt(pre + "W.csv", r["W"], delimiter=",", fmt="%d")
        np.savetxt(pre + "P.csv", r["P"], delimiter=",", fmt="%d")
        if kmax > 0:
            np.savetxt(pre + "phi.csv", r["phi"], delimiter=",", fmt="%.17g")
        longlist(r["comp"]).to_csv(pre + "comp.csv", index=False)
        longlist(r["lib"]).to_csv(pre + "lib.csv", index=False)
        json.dump(dict(name=name, kmax=kmax, resid=resid, a=r["a"], z1=[float(z) for z in r["z1"]],
                       full=[float(z) for z in r["full"]], pvals=r["pvals"]), open(pre + "meta.json", "w"))
        summary.append(dict(case=k, name=name, n=X.shape[0], p=X.shape[1], kmax=kmax, resid=resid,
                            first=" ".join(f"{z + 1:.4f}" for z in r["z1"]),
                            full=" ".join(f"{z + 1:.4f}" for z in r["full"]),
                            n_extra=len(r["full"]) - len(r["z1"]), pvals=" ".join(f"{v:.3f}" for v in r["pvals"])))
        print(summary[-1], flush=True)
    pd.DataFrame(summary).to_csv(f"{OUT}/cases.csv", index=False)

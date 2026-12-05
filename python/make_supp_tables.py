"""Tables and figures of the Supplementary Material (Sections S4-S6) from the R results.
Usage: python3 make_supp_tables.py RESULTS_DIR OUTDIR
Writes OUTDIR/supp_<name>.tex (complete table environments, with the labels used in the
Supplementary Material) and OUTDIR/../fig_grid.pdf, OUTDIR/../fig_alpha.pdf."""
import glob, os, sys
import numpy as np, pandas as pd

RD, OD = sys.argv[1], sys.argv[2]
os.makedirs(OD, exist_ok=True)
FIGDIR = os.path.dirname(os.path.abspath(OD))
NAME = {"HLLH_first": "HLLH (Stage 1)"}
COMP6 = ["HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP"]


def load(group):
    fs = [f for f in glob.glob(os.path.join(RD, f"{group}_*.csv"))]
    d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""]) for f in fs], ignore_index=True)
    assert (d.reps == 200).all() and (d.n_fail == 0).all(), group
    d["case"] = d["case"].fillna("-"); d["study"] = d["study"].fillna("-")
    return d


def fk(v):
    if pd.isna(v): return ""
    return f"{v:.0f}" if v >= 99.5 else f"{v:.2f}"


def f2(v):
    return "" if pd.isna(v) else f"{v:.2f}"


def get(d, col, **kw):
    x = d
    for k, v in kw.items():
        x = x[np.isclose(x[k], v)] if isinstance(v, float) else x[x[k] == v]
    return x[col].iloc[0] if len(x) else np.nan


def write(name, txt):
    open(os.path.join(OD, f"supp_{name}.tex"), "w").write(txt)


NOISE = {"iid": "independent", "ar1": "AR(1)", "ma1": "MA(1)", "toep0.5": r"Toeplitz, $\rho=0.5$",
         "toep0.9": r"Toeplitz, $\rho=0.9$", "equi0.3": r"equicorrelation $0.3$", "factor3": "three factors",
         "t3": "$t_3$"}

# ---------------------------------------------------------------- null designs
d = load("null")
M7 = ["HLLH_first", "HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP"]
L = [r"\begin{table}[!htbp]",
     r"\caption{Null designs (noise of Study~2, no change): mean number of detected change points per replicate ($N=200$).\label{tab:null}}",
     r"\centering\small", r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{lll" + "c" * len(M7) + "}", r"\toprule",
     "$n$ & Noise & $p$ & " + " & ".join(NAME.get(m, m) for m in M7) + r"\\", r"\midrule"]
for n in (250, 500):
    for dep in ("iid", "ar1", "ma1"):
        for p in (100, 1000, 5000):
            row = [str(n) if (dep == "iid" and p == 100) else "", NOISE[dep] if p == 100 else "", str(p)]
            row += [fk(get(d, "mean_Khat", noise=dep, n=n, p=p, method=m)) for m in M7]
            L.append(" & ".join(row) + r"\\")
    if n == 250: L.append(r"\midrule")
L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
write("null", "\n".join(L))

# ---------------------------------------------------------------- size: first / plain / implemented
d = load("size")
rules = [("HLLH_first", "first"), ("HLLH:kmax=0,resid=first", "plain"), ("HLLH", "impl.")]
rows = [("null", "iid"), ("null", "ar1"), ("null", "ma1"), ("crossdep", "toep0.5"), ("crossdep", "toep0.9"),
        ("crossdep", "equi0.3"), ("crossdep", "factor3"), ("new", "t3"), ("hetero", "iid"), ("hetero", "ar1")]
L = [r"\begin{table}[!htbp]",
     r"\caption{Mean number of detected change points per replicate when there is no change ($p=1000$, $N=200$): first stage only, plain permutation second stage ($k_{\max}=0$, residuals from the first stage) and implemented second stage (autoregressive sieve, residuals from the liberal detection). Rows: the null versions of the designs of Section~S5.1 (noise of Study~2; four cross-sectional dependence structures; log-uniform noise scales) and block E2 ($t_3$) of the main text.\label{tab:size}}",
     r"\centering\small", r"\begin{tabular}{lcccccc}", r"\toprule",
     r" & \multicolumn{3}{c}{$n=250$} & \multicolumn{3}{c}{$n=500$}\\", r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
     r"Noise & first & plain & impl. & first & plain & impl.\\", r"\midrule"]
for g, dep in rows:
    lab = ("log-uniform scales, " + NOISE[dep]) if g == "hetero" else NOISE[dep]
    vals = []
    for n in (250, 500):
        for m, _ in rules:
            vals.append(f2(get(d, "mean_Khat", group=g, noise=dep, n=n, method=m)))
    L.append(" & ".join([lab] + vals) + r"\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("size", "\n".join(L))

# ---------------------------------------------------------------- calibrated jumps
d = load("calibrated")
CAL = [("S1", "iid", "x1", "independent, $m=1$"), ("S1", "iid", "x2", "independent, $m=2$"),
       ("S1", "iid", "x4", "independent, $m=4$"), ("S1dep", "ar1", "x2", "AR(1), $m=2$"),
       ("S1dep", "ar1", "x4", "AR(1), $m=4$"), ("S1dep", "ma1", "x2", "MA(1), $m=2$"), ("S1dep", "ma1", "x4", "MA(1), $m=4$")]
L = [r"\begin{table*}[!htbp]",
     r"\caption{HLLH under the designs with calibrated jumps ($\Delta_l=m\tau_l$): proportion of replicates with $\hat K=K$; detection rate of each change point (an estimate within $\alpha_n/2$); mean absolute location error over the detected change points (MAE); mean number of spurious estimates per replicate ($N=200$). The change at $z_1$ affects five components only.\label{tab:cal-full}}",
     r"\centering\small", r"\begin{tabular}{llccccccc}", r"\toprule",
     r"Noise, $m$ & $p$ & $\hat K=K$ & $z_1$ & $z_2$ & $z_3$ & $z_4$ & MAE & Spurious\\", r"\midrule"]
for n in (250, 500):
    K = 3 if n == 250 else 4
    L += [rf"\multicolumn{{9}}{{c}}{{$n={n}$, $K={K}$}}\\", r"\midrule"]
    for st, dep, case, lab in CAL:
        for p in (100, 1000, 5000):
            r = d[(d.study == st) & (d.noise == dep) & (d.case == case) & (d.n == n) & (d.p == p) & (d.method == "HLLH")].iloc[0]
            maes = [r[f"mae_z{k}"] for k in range(1, K + 1) if not pd.isna(r[f"mae_z{k}"])]
            dets = [f2(r[f"det_z{k}"]) for k in range(1, 5)] if K == 4 else [f2(r[f"det_z{k}"]) for k in range(1, 4)] + ["--"]
            L.append(" & ".join([lab if p == 100 else "", str(p), f2(r.P_exact)] + dets +
                                [f2(np.mean(maes)) if maes else "", f2(r.spurious_per_rep)]) + r"\\")
    if n == 250: L.append(r"\midrule")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}", ""]
write("cal_full", "\n".join(L))
# comparison: P(K=K) for all methods
L = [r"\begin{table*}[!htbp]",
     r"\caption{Designs with calibrated jumps: proportion of replicates with $\hat K=K$ for HLLH and the competing methods ($N=200$).\label{tab:cal-comp}}",
     r"\centering\small", r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{ll" + "c" * 12 + "}", r"\toprule",
     r" & & \multicolumn{6}{c}{$n=250$} & \multicolumn{6}{c}{$n=500$}\\", r"\cmidrule(lr){3-8}\cmidrule(lr){9-14}",
     "Noise, $m$ & $p$ & " + " & ".join(COMP6 * 2) + r"\\", r"\midrule"]
for st, dep, case, lab in CAL:
    for p in (100, 1000, 5000):
        vals = [f2(get(d, "P_exact", study=st, noise=dep, case=case, n=n, p=p, method=m)) for n in (250, 500) for m in COMP6]
        L.append(" & ".join([lab if p == 100 else "", str(p)] + vals) + r"\\")
L += [r"\bottomrule", r"\end{tabular}}", r"\end{table*}", ""]
write("cal_comp", "\n".join(L))

# ---------------------------------------------------------------- heterogeneous noise
d = load("hetero")
L = [r"\begin{table*}[!htbp]",
     r"\caption{Changes confined to the least noisy components ($\sigma_l$ log-uniform on $[0.1,10]$, changes only in the $20\%$ of components with the smallest $\sigma_l$; $p=1000$, $N=200$): mean number of detected change points when there is no change, and mean detection rate for $s$ affected components per change and jumps of $m$ long-run standard deviations.\label{tab:hetero}}",
     r"\centering\small", r"\resizebox{\textwidth}{!}{%",
     r"\begin{tabular}{lllc@{\hspace{1.0em}}ccc@{\hspace{1.0em}}ccc@{\hspace{1.0em}}ccc}", r"\toprule",
     r" & & & No change & \multicolumn{3}{c}{$s=5$} & \multicolumn{3}{c}{$s=20$} & \multicolumn{3}{c}{$s=100$}\\",
     r"\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){11-13}",
     r"Noise & $n$ & Method & $\hat K$ & $m=1$ & $m=2$ & $m=3$ & $m=1$ & $m=2$ & $m=3$ & $m=1$ & $m=2$ & $m=3$\\", r"\midrule"]
for dep in ("iid", "ar1"):
    for n in (250, 500):
        for i, m in enumerate(COMP6):
            row = [NOISE[dep] if (i == 0 and n == 250) else "", str(n) if i == 0 else "", m,
                   fk(get(d, "mean_Khat", noise=dep, n=n, case="null", method=m))]
            row += [f2(get(d, "det_mean", noise=dep, n=n, case=f"s{s}m{mm}", method=m)) for s in (5, 20, 100) for mm in (1, 2, 3)]
            L.append(" & ".join(row) + r"\\")
        if not (dep == "ar1" and n == 500): L.append(r"\midrule")
L += [r"\bottomrule", r"\end{tabular}}", r"\end{table*}", ""]
write("hetero", "\n".join(L))

# ---------------------------------------------------------------- cross-sectional dependence
d = load("crossdep")
_ks = [c[5:] for c in d.columns if c.startswith("det_z") and "mae_z" + c[5:] in d.columns]
_num = sum(d["det_z" + k].fillna(0) * d["mae_z" + k].fillna(0) for k in _ks)
_den = sum(d["det_z" + k].fillna(0) for k in _ks)
d["mae_pooled"] = (_num / _den).where(_den > 0)   # mean error over all detected (change point, replicate) pairs
f1 = lambda v: "" if pd.isna(v) else f"{v:.1f}"
L = [r"\begin{table*}[!htbp]",
     r"\caption{Cross-sectionally dependent noise ($p=1000$, $N=200$): mean number of detected change points when there is no change, and mean $\hat K$, mean detection rate (Det) and mean absolute location error over the detected change points (MAE) for jumps of $m$ noise standard deviations (Study~1 change structure, $K=3$ for $n=250$ and $K=4$ for $n=500$). The MAE is not informative for methods with a mean $\hat K$ far above $K$.\label{tab:crossdep}}",
     r"\centering\footnotesize", r"\begin{tabular}{lllccccccc}", r"\toprule",
     r" & & & No change & \multicolumn{3}{c}{$m=1$} & \multicolumn{3}{c}{$m=2$}\\", r"\cmidrule(lr){5-7}\cmidrule(lr){8-10}",
     r"Noise & $n$ & Method & $\hat K$ & $\hat K$ & Det & MAE & $\hat K$ & Det & MAE\\", r"\midrule"]
kinds = ["toep0.5", "toep0.9", "equi0.3", "factor3"]
for ki, kd in enumerate(kinds):
    for n in (250, 500):
        for i, m in enumerate(COMP6):
            row = [NOISE[kd] if (i == 0 and n == 250) else "", str(n) if i == 0 else "", m,
                   fk(get(d, "mean_Khat", noise=kd, n=n, case="m0", method=m))]
            for c in ("m1", "m2"):
                row += [fk(get(d, "mean_Khat", noise=kd, n=n, case=c, method=m)), f2(get(d, "det_mean", noise=kd, n=n, case=c, method=m)),
                        f1(get(d, "mae_pooled", noise=kd, n=n, case=c, method=m))]
            L.append(" & ".join(row) + r"\\")
        if not (ki == 3 and n == 500): L.append(r"\midrule" if n == 500 else r"\cmidrule(lr){2-10}")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}", ""]
write("crossdep", "\n".join(L))

# ---------------------------------------------------------------- original designs: study tables
d = load("original")
# detection of each change point (HLLH full procedure)
ORIG = [("S1", "iid", "-", "Study 1"), ("S2", "iid", "sparse", "Study 2 (a), sparse"), ("S2", "iid", "dense", "Study 2 (a), dense"),
        ("S2", "ar1", "sparse", "Study 2 (b), sparse"), ("S2", "ar1", "dense", "Study 2 (b), dense"),
        ("S2", "ma1", "sparse", "Study 2 (c), sparse"), ("S2", "ma1", "dense", "Study 2 (c), dense"),
        ("S3", "iid", "sparse", "Study 3, sparse"), ("S3", "iid", "dense", "Study 3, dense")]
L = [r"\begin{table*}[!htbp]",
     r"\caption{HLLH (full procedure) in Studies 1--3: detection rate of each change point (an estimate within $\alpha_n/2$) and mean number of spurious estimates per replicate (Sp.) ($N=200$). Compare with the jump sizes in Table~\ref{tab:snr}.\label{tab:orig-full}}",
     r"\centering\small", r"\begin{tabular}{llcccc@{\hspace{1.5em}}ccccc}", r"\toprule",
     r" & & \multicolumn{4}{c}{$n=250$} & \multicolumn{5}{c}{$n=500$}\\", r"\cmidrule(lr){3-6}\cmidrule(lr){7-11}",
     r"Design & $p$ & $z_1$ & $z_2$ & $z_3$ & Sp. & $z_1$ & $z_2$ & $z_3$ & $z_4$ & Sp.\\", r"\midrule"]
for st, dep, case, lab in ORIG:
    for p in (100, 1000, 5000):
        row = [lab if p == 100 else "", str(p)]
        for n in (250, 500):
            r = d[(d.study == st) & (d.noise == dep) & (d.case == case) & (d.n == n) & (d.p == p) & (d.method == "HLLH")].iloc[0]
            row += [f2(r[f"det_z{k}"]) for k in range(1, (3 if n == 250 else 4) + 1)] + [f2(r.spurious_per_rep)]
        L.append(" & ".join(row) + r"\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}", ""]
write("orig_full", "\n".join(L))

# ---------------------------------------------------------------- sensitivity
d = load("sens")
VAR = [("HLLH", "default"), ("HLLH:c=0.5", "$c=0.5$"), ("HLLH:c=0.9", "$c=0.9$"), ("HLLH:d=0.3", "$d=0.3$"),
       ("HLLH:d=0.5", "$d=0.5$"), ("HLLH:kappa=1.5", r"$\kappa=1.5$"), ("HLLH:kappa=3", r"$\kappa=3.0$"),
       ("HLLH:tau=3", r"$N_{\min}=3$"), ("HLLH:gamma=0.01", r"$\beta=0.01$"), ("HLLH:gamma=0.1", r"$\beta=0.1$"),
       ("HLLH:B=50", "$B=50$"), ("HLLH:B=200", "$B=200$"), ("HLLH:kmax=0", r"$k_{\max}=0$"),
       ("HLLH:kmax=4", r"$k_{\max}=4$"), ("HLLH:resid=first", "residuals from first stage")]
L = [r"\begin{table}[!htbp]", r"\centering\small",
     r"\caption{Sensitivity of HLLH to its tuning parameters ($n=250$, $p=1000$, full procedure, $N=200$). Columns 2--4: mean number of detected change points per replicate in the corresponding no-change designs of Table~S7; column 5: proportion with $\hat K=K$ in Study~2~(a), dense; column 6: mean detection rate in the design with calibrated jumps, $m=1$.}\label{tab:sens}",
     r"\begin{tabular}{lccccc}", r"\toprule",
     r"Variant & independent & AR(1) & equicorr.\ $0.3$ & Study 2 (a), dense & calibrated, $m=1$\\", r"\midrule"]
for m, lab in VAR:
    x = d[d.method == m]
    L.append(" & ".join([lab, f2(get(x, "mean_Khat", group="null", noise="iid")), f2(get(x, "mean_Khat", group="null", noise="ar1")),
                         f2(get(x, "mean_Khat", group="crossdep", noise="equi0.3")), f2(get(x, "P_exact", study="S2", case="dense")),
                         f2(get(x, "det_mean", study="S1", case="x1"))]) + r"\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("sens", "\n".join(L))

# ---------------------------------------------------------------- GARCH and long memory
g = load("garch"); nw = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(RD, "new_HLLH*.csv"))])
nl = load("null")
def gv(src, col, m, **kw):
    return get(src[src.method == m], col, **kw)
TOP = [("E1: Gaussian, independent", nw, dict(noise="G-iid", n=500, s=0)), ("E3: Gaussian AR(1)", nw, dict(noise="G-ar", n=500, s=0)),
       ("S5.1: MA(1), noise of Study 2", nl, dict(noise="ma1", n=500, p=1000)), (r"E4: equicorrelation $0.3$", nw, dict(noise="equi0.3", n=500, s=0)),
       ("E4: three factors", nw, dict(noise="factor3", n=500, s=0)), ("E2: $t_3$", nw, dict(noise="t3", n=500, s=0)),
       ("GARCH(1,1), independent across components", g, dict(noise="garch-ind", s=0)),
       ("GARCH(1,1), volatility common to all components", g, dict(noise="garch-common", s=0)),
       ("ARFIMA$(0,0.3,0)$ (long memory)", g, dict(noise="arfima0.3", s=0)), ("E6: mixed, AR(1)", nw, dict(noise="mixed-ar", n=500, s=0))]
L = [r"\begin{table}[!htbp]", r"\centering\small",
     r"\caption{Volatility clustering and long memory ($n=500$, $p=1000$, $N=200$). Top: mean number of detected change points per replicate when there is no change, first stage and full procedure. Bottom: mean detection rate and proportion with $\hat K=K$ under changes ($s$ affected components per change point, jumps $\pm m\tau_l$), and spurious estimates per replicate of the full procedure. E1--E4, E6: blocks of Section~6 of the main text.}\label{tab:garch}",
     r"\begin{tabular}{lcc}", r"\toprule", r"Noise (no change) & first stage & full procedure\\", r"\midrule"]
for lab, src, kw in TOP:
    L.append(f"{lab} & {f2(gv(src, 'mean_Khat', 'HLLH_first', **kw))} & {f2(gv(src, 'mean_Khat', 'HLLH', **kw))}" + r"\\")
L += [r"\bottomrule", r"\end{tabular}", "", r"\medskip", r"\begin{tabular}{lccccc}", r"\toprule",
      r" & \multicolumn{2}{c}{detection rate} & \multicolumn{2}{c}{$\hat K=K$} & spurious\\",
      r"Design & first & full & first & full & full\\", r"\midrule"]
BOT = [(r"E1; $s=333$, $m=0.5$", nw, dict(noise="G-iid", n=500, s=333)),
       (r"E3; $s=333$, $m=0.5$", nw, dict(noise="G-ar", n=500, s=333)),
       (r"E2 ($t_5$); $s=333$, $m=0.5$", nw, dict(noise="t5", n=500, s=333)),
       (r"common GARCH(1,1); $s=50$, $m=1$", g, dict(noise="garch-common", s=50))]
for lab, src, kw in BOT:
    L.append(" & ".join([lab, f2(gv(src, "det_mean", "HLLH_first", **kw)), f2(gv(src, "det_mean", "HLLH", **kw)),
                         f2(gv(src, "P_exact", "HLLH_first", **kw)), f2(gv(src, "P_exact", "HLLH", **kw)),
                         f2(gv(src, "spurious_per_rep", "HLLH", **kw))]) + r"\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("garch", "\n".join(L))

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
d = load("grid")
S = [2, 5, 20, 100, 333]; MM = [0.5, 1, 1.5, 2, 3]
fig, axes = plt.subplots(2, 6, figsize=(13, 4.6), constrained_layout=True)
for i, n in enumerate((250, 500)):
    for j, meth in enumerate(COMP6):
        Z = np.array([[get(d, "det_mean", n=n, case=f"s{s}m{m:g}", method=meth) for s in S] for m in MM])
        ax = axes[i, j]; im = ax.imshow(Z, origin="lower", cmap="Blues", vmin=0, vmax=1, aspect="auto")
        for a in range(len(MM)):
            for b in range(len(S)):
                ax.text(b, a, f"{Z[a, b]:.2f}", ha="center", va="center", fontsize=6.5, color="white" if Z[a, b] > 0.6 else "#222222")
        ax.set_xticks(range(len(S)), [str(s) for s in S]); ax.set_yticks(range(len(MM)), [f"{m:g}" for m in MM])
        if i == 0: ax.set_title(meth, fontsize=10)
        if i == 1: ax.set_xlabel("$s$")
        if j == 0: ax.set_ylabel(f"$n={n}$\n$m$")
fig.colorbar(im, ax=axes, shrink=0.8, label="detection rate")
fig.savefig(os.path.join(FIGDIR, "fig_grid.pdf")); plt.close(fig)
spur_grid = d.groupby("method").spurious_per_rep.max().round(2).to_dict()
khat_null = {}
# alpha sensitivity
fs = glob.glob(os.path.join(RD, "alpha_*.csv")); a = pd.concat([pd.read_csv(f) for f in fs])
a["alpha_used"] = a.method.str.extract(r"alpha=(\d+)").astype(int)
fig, axes = plt.subplots(2, 4, figsize=(12, 5), constrained_layout=True, sharey="row")
cols = {(5, 2.0): "#1f5fa8", (50, 1.5): "#2a9d8f", (333, 0.5): "#d17a22"}
for j, (nz, n) in enumerate([("G-iid", 250), ("G-iid", 500), ("G-ar", 250), ("G-ar", 500)]):
    x = a[(a.noise == nz) & (a.n == n)]
    ax = axes[0, j]
    for (s, m), c in cols.items():
        y = x[(x.s == s) & np.isclose(x.m, m)].sort_values("alpha_used")
        ax.plot(y.alpha_used, y.det_mean, "-o", color=c, lw=2, ms=4, label=f"$s={s}$, $m={m:g}$")
    dflt = int(np.floor(0.7 * np.sqrt(n * np.log(n))))
    ax.axvline(dflt, color="#888888", lw=1, ls="--")
    ax.set_title(("E1, Gaussian" if nz == "G-iid" else "E3, AR(1)") + f", $n={n}$", fontsize=10)
    if j == 0: ax.set_ylabel("detection rate")
    ax.set_ylim(-0.03, 1.03)
    ax2 = axes[1, j]
    y = x[x.s == 0].sort_values("alpha_used")
    ax2.plot(y.alpha_used, y.mean_Khat, "-o", color="#555555", lw=2, ms=4)
    ax2.axvline(dflt, color="#888888", lw=1, ls="--")
    ax2.set_xlabel(r"$\alpha_n$"); ax2.set_ylim(-0.005, 0.1)
    if j == 0: ax2.set_ylabel(r"mean $\hat K$, no change")
axes[0, 0].legend(frameon=False, fontsize=8)
fig.savefig(os.path.join(FIGDIR, "fig_alpha.pdf")); plt.close(fig)
alpha_null_max = a[a.s == 0].mean_Khat.max()
print("max spurious per method on the grid:", spur_grid)
print("alpha: max mean Khat when there is no change:", alpha_null_max)
print(a[a.s > 0].groupby(["noise", "n", "s"]).det_mean.agg(["min", "max"]).round(2))

# ---------------------------------------------------------------- original designs: all methods, p = 1000
d = load("original")
ORIG = [("S1", "iid", "-", "Study 1"), ("S2", "iid", "sparse", "Study 2 (a), sparse"), ("S2", "iid", "dense", "Study 2 (a), dense"),
        ("S2", "ar1", "sparse", "Study 2 (b), sparse"), ("S2", "ar1", "dense", "Study 2 (b), dense"),
        ("S2", "ma1", "sparse", "Study 2 (c), sparse"), ("S2", "ma1", "dense", "Study 2 (c), dense"),
        ("S3", "iid", "sparse", "Study 3, sparse"), ("S3", "iid", "dense", "Study 3, dense")]
L = [r"\begin{table*}[!htbp]",
     r"\caption{Studies 1--3 with $p=1000$, all methods: mean number of detected change points ($\hat K$) and mean detection rate (Det, an estimate within $\alpha_n/2$ of the change point); $K=3$ for $n=250$ and $K=4$ for $n=500$, $N=200$. The detection rates of each change point of HLLH for $p\in\{100,1000,5000\}$ are given in Table~\ref{tab:orig-full}.\label{tab:orig-comp}}",
     r"\centering\resizebox{\textwidth}{!}{%", r"\begin{tabular}{ll" + "cc" * len(COMP6) + "}", r"\toprule",
     r" & & " + " & ".join(rf"\multicolumn{{2}}{{c}}{{{m}}}" for m in COMP6) + r"\\",
     "".join(rf"\cmidrule(lr){{{3 + 2 * i}-{4 + 2 * i}}}" for i in range(len(COMP6))),
     r"Design & $n$ & " + " & ".join([r"$\hat K$ & Det"] * len(COMP6)) + r"\\", r"\midrule"]
for j, (st, nz, cs, name) in enumerate(ORIG):
    for i, n in enumerate((250, 500)):
        row = [name if i == 0 else "", str(n)]
        for m in COMP6:
            row += [fk(get(d, "mean_Khat", study=st, noise=nz, case=cs, n=n, p=1000, method=m)),
                    f2(get(d, "det_mean", study=st, noise=nz, case=cs, n=n, p=1000, method=m))]
        L.append(" & ".join(row) + r"\\")
    if j < len(ORIG) - 1: L.append(r"\addlinespace[2pt]")
L += [r"\bottomrule", r"\end{tabular}}", r"\end{table*}", ""]
write("orig_comp", "\n".join(L))

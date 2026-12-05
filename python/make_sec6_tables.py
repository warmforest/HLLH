"""LaTeX tables of Section 6 (designs E1-E6) and of the matching Supplementary tables.

Reads every result file it can find and writes complete table environments to OUTDIR:
  sec6_n250.tex, sec6_n500.tex   main tables, E1-E4 and E6 (p = 1000)
  sec6_e5.tex                    E5, transient changes (n = 700)
  supp_sec6_full_n250.tex, supp_sec6_full_n500.tex   all measures incl. P(K=K), spurious,
                                 first stage of HLLH and the oracle-scaled ESAC
  supp_sec6_p5000.tex            E6 with p = 5000
Cells without a result are left empty.  Cells based on fewer than 200 replications are printed in
red, with a note under the table (there are none in the shipped results).

Usage: python3 make_sec6_tables.py OUTDIR [result files or directories ...]
Inputs are output files of R/run_competitors.R (default: results_R/).
Later files override earlier ones for the same cell, and runs with more replications always
override runs with fewer."""
import glob
import os
import sys

import numpy as np
import pandas as pd

MAIN = ["HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP"]
EXTRA = ["HLLH (Stage 1)", "ESAC-oracle"]
ALIAS = {"ESAC_oracle": "ESAC-oracle", "HLLH_first": "HLLH (Stage 1)"}
NOISES = [("E1", "G-iid", "E1: Gaussian"), ("E2", "t5", "E2: $t_5$"), ("E2", "t3", "E2: $t_3$"),
          ("E3", "G-ar", "E3: AR(1)"), ("E4", "equi0.3", "E4: equicorrelation"), ("E4", "factor3", "E4: three factors"),
          ("E6", "mixed-ar", "E6: mixed, AR(1)")]
CFG = [(5, 2.0), (50, 1.5), (333, 0.5)]
BUMPS = [("bump-iidG", 5, 2.0), ("bump-iidG", 50, 1.0), ("bump-iidG", 50, 1.5), ("bump-arG", 5, 2.0), ("bump-arG", 50, 1.5)]


def pooled_mae(d):
    """Mean absolute location error over all detected (change point, replicate) pairs:
    sum_k det_k * mae_k / sum_k det_k, where mae_k is the mean error of z_k over the replicates
    in which z_k is detected (metrics.R)."""
    ks = [c[5:] for c in d.columns if c.startswith("det_z") and "mae_z" + c[5:] in d.columns]
    num = sum(d["det_z" + k].fillna(0) * d["mae_z" + k].fillna(0) for k in ks) if ks else np.nan
    den = sum(d["det_z" + k].fillna(0) for k in ks) if ks else np.nan
    return (num / den).where(den > 0) if ks else np.nan


def load_one(path):
    d = pd.read_csv(path)
    if d.empty:
        return None
    out = pd.DataFrame()
    out["block"] = d["study"]; out["noise"] = d["noise"]
    out["det"] = d.get("det_mean", np.nan); out["spur"] = d.get("spurious_per_rep", np.nan)
    out["sec"] = d.get("sec_per_rep", np.nan); out["P_exact"] = d.get("P_exact", np.nan)
    out["mae"] = pooled_mae(d)
    for c in ("n", "p", "s", "m", "reps", "mean_Khat"):
        out[c] = d[c]
    out["method"] = d["method"].replace(ALIAS)
    out["src"] = path
    return out


def load(paths):
    files = []
    for p in paths:
        files += sorted(glob.glob(os.path.join(p, "*.csv"))) if os.path.isdir(p) else [p]
    frames = [f for f in (load_one(x) for x in files if os.path.exists(x)) if f is not None]
    if not frames:
        return pd.DataFrame(columns=["block", "noise", "n", "p", "s", "m", "method", "reps"])
    d = pd.concat(frames, ignore_index=True)
    d = d[d["noise"].isin([x[1] for x in NOISES] + ["bump-iidG", "bump-arG"])]
    d["m"] = d["m"].astype(float); d["s"] = d["s"].astype(int)
    d["order"] = np.arange(len(d))
    # more replications win; among equal replications the later file wins
    d = d.sort_values(["reps", "order"]).drop_duplicates(["noise", "n", "p", "s", "m", "method"], keep="last")
    return d


def cell(d, noise, n, p, s, m, method, col, fmt):
    r = d[(d.noise == noise) & (d.n == n) & (d.p == p) & (d.s == s) & (np.isclose(d.m, m)) & (d.method == method)]
    if r.empty or pd.isna(r.iloc[0][col]):
        return ""
    v = float(r.iloc[0][col])
    txt = fmt(v)
    return txt if r.iloc[0]["reps"] >= 200 else r"\textcolor{red}{" + txt + "}"


def fk(v):
    return f"{v:.0f}" if v >= 99.5 else f"{v:.2f}"


def f2(v):
    return f"{v:.2f}"


def f1(v):
    return f"{v:.1f}"


def main_table(d, n, p=1000, label=None, methods=MAIN, full=False):
    K = 3 if n == 250 else 4
    if full:
        cols = "llc" + "ccccc" * 3
        head1 = r"Noise & Method & No change & " + " & ".join(
            rf"\multicolumn{{5}}{{c}}{{$s={s}$, $m={m:g}$}}" for s, m in CFG) + r"\\"
        cm = "".join(rf"\cmidrule(lr){{{4 + 5 * i}-{8 + 5 * i}}}" for i in range(3))
        head2 = r" & & $\hat K$ & " + " & ".join([r"$\hat K$ & $\hat K{=}K$ & Det & MAE & Sp."] * 3) + r"\\"
    else:
        cols = "llc" + "cc" * 3
        head1 = r"Noise & Method & No change & " + " & ".join(
            rf"\multicolumn{{2}}{{c}}{{$s={s}$, $m={m:g}$}}" for s, m in CFG) + r"\\"
        cm = "".join(rf"\cmidrule(lr){{{4 + 2 * i}-{5 + 2 * i}}}" for i in range(3))
        head2 = r" & & $\hat K$ & " + " & ".join([r"$\hat K$ & Det"] * 3) + r"\\"
    lines = [r"\begin{tabular}{" + cols + "}", r"\toprule", head1, cm, head2, r"\midrule"]
    for bi, (blk, noise, name) in enumerate(NOISES):
        for mi, meth in enumerate(methods):
            row = [name if mi == 0 else "", meth, cell(d, noise, n, p, 0, 0.0, meth, "mean_Khat", fk)]
            for s, m in CFG:
                row.append(cell(d, noise, n, p, s, m, meth, "mean_Khat", fk))
                if full:
                    row.append(cell(d, noise, n, p, s, m, meth, "P_exact", f2))
                row.append(cell(d, noise, n, p, s, m, meth, "det", f2))
                if full:
                    row.append(cell(d, noise, n, p, s, m, meth, "mae", f1))
                    row.append(cell(d, noise, n, p, s, m, meth, "spur", f2))
            lines.append(" & ".join(row) + r"\\")
        if bi < len(NOISES) - 1:
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines), K


def wrap(body, caption, label, star=True, size=r"\footnotesize"):
    env = "table*" if star else "table"
    return (f"\\begin{{{env}}}[!htbp]\n\\caption{{{caption}\\label{{{label}}}}}\n\\centering{size}\n"
            f"\\resizebox{{\\textwidth}}{{!}}{{%\n{body}}}\n\\end{{{env}}}\n")


def prelim_note(d, sel):
    x = d[sel]
    if len(x) and (x["reps"] < 200).any():
        return r" \textcolor{red}{[Entries in red: $N=" + \
            "/".join(str(int(v)) for v in sorted(x.loc[x.reps < 200, "reps"].unique())) + r"$ replications.]}"
    return ""


if __name__ == "__main__":
    od = sys.argv[1] if len(sys.argv) > 1 else "tables"
    os.makedirs(od, exist_ok=True)
    d = load(sys.argv[2:] or ["results_R"])
    for n in (250, 500):
        K = 3 if n == 250 else 4
        body, _ = main_table(d, n)
        cap = (rf"Designs E1--E4 and E6 with $n={n}$ ($K={K}$) and $p=1000$: mean number of detected change "
               r"points ($\hat K$) when there is no change and, for $s$ affected components per change with jumps of $m$ "
               r"long-run standard deviations, mean $\hat K$ and mean detection rate (Det, an estimate within "
               r"$\alpha_n/2$ of the change point); $N=200$.")
        cap += prelim_note(d, (d.n == n) & (d.p == 1000) & d.method.isin(MAIN))
        open(os.path.join(od, f"sec6_n{n}.tex"), "w").write(wrap(body, cap, f"tab:E{n}"))
        body, _ = main_table(d, n, methods=MAIN + EXTRA, full=True)
        cap = (rf"Blocks E1--E4 and E6, $n={n}$, $p=1000$, complete results: mean $\hat K$, proportion of "
               r"replicates with $\hat K=K$, mean detection rate (Det), mean absolute location error over the detected "
               r"change points (MAE) and mean number of spurious estimates per replicate (Sp.). The MAE is not "
               r"informative for methods with a mean $\hat K$ far above $K$, which place estimates close to every "
               r"time point. HLLH (Stage 1): HLLH stopped after the first stage; ESAC-oracle: ESAC applied to the data divided by the "
               r"true long-run noise scale of each component, without rescaling by the package.")
        cap += prelim_note(d, (d.n == n) & (d.p == 1000))
        open(os.path.join(od, f"supp_sec6_full_n{n}.tex"), "w").write(wrap(body, cap, f"tab:E{n}full"))
    # E5
    cols = "l" + "cc" * len(BUMPS)
    h1 = "Noise & " + " & ".join([r"\multicolumn{6}{c}{independent}", r"\multicolumn{4}{c}{AR(1)}"]) + r"\\"
    h2 = "Method & " + " & ".join(rf"\multicolumn{{2}}{{c}}{{$s={s}$, $m={m:g}$}}" for _, s, m in BUMPS) + r"\\"
    h3 = " & " + " & ".join([r"$\hat K$ & Det"] * len(BUMPS)) + r"\\"
    lines = [r"\begin{tabular}{" + cols + "}", r"\toprule", h1, r"\cmidrule(lr){2-7}\cmidrule(lr){8-11}", h2,
             "".join(rf"\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(BUMPS))), h3, r"\midrule"]
    for meth in MAIN + EXTRA:
        row = [meth]
        for noise, s, m in BUMPS:
            row += [cell(d, noise, 700, 1000, s, m, meth, "mean_Khat", fk), cell(d, noise, 700, 1000, s, m, meth, "det", f2)]
        lines.append(" & ".join(row) + r"\\")
        if meth == MAIN[-1]:
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    cap = (r"Design E5, transient changes ($n=700$, $p=1000$, three bumps of length $100$, $K=6$): mean $\hat K$ "
           r"and mean detection rate (Det); $N=200$. HLLH (Stage 1): HLLH stopped after the first stage; ESAC-oracle: ESAC applied to the data divided by the true long-run standard deviations.")
    cap += prelim_note(d, d.n == 700)
    open(os.path.join(od, "sec6_e5.tex"), "w").write(wrap("\n".join(lines), cap, "tab:E5"))
    # p = 5000
    lines = [r"\begin{tabular}{llc" + "cc" * 3 + "}", r"\toprule",
             r"$n$ & Method & No change & " + " & ".join(rf"\multicolumn{{2}}{{c}}{{$s={s}$, $m={m:g}$}}" for s, m in CFG) + r"\\",
             "".join(rf"\cmidrule(lr){{{4 + 2 * i}-{5 + 2 * i}}}" for i in range(3)),
             r" & & $\hat K$ & " + " & ".join([r"$\hat K$ & Det"] * 3) + r"\\", r"\midrule"]
    for n in (250, 500):
        for mi, meth in enumerate(MAIN + EXTRA):
            row = [str(n) if mi == 0 else "", meth, cell(d, "mixed-ar", n, 5000, 0, 0.0, meth, "mean_Khat", fk)]
            for s, m in CFG:
                row += [cell(d, "mixed-ar", n, 5000, s, m, meth, "mean_Khat", fk), cell(d, "mixed-ar", n, 5000, s, m, meth, "det", f2)]
            lines.append(" & ".join(row) + r"\\")
        if n == 250:
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    cap = r"Block E6 with $p=5000$: mean $\hat K$ and mean detection rate (Det); $N=200$." + prelim_note(d, d.p == 5000)
    open(os.path.join(od, "supp_sec6_p5000.tex"), "w").write(wrap("\n".join(lines), cap, "tab:E6p5000"))
    have = d.groupby(["n", "p"]).size().to_dict() if len(d) else {}
    print("cells read per (n, p):", have)
    print("tables written to", od)

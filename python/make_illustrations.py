"""Illustrative figures of Sections 3 and 4 of the main text.  The sample-level figure (fig_hbag_sample.pdf) is computed with the full procedure
(python/hllh.py, which gives the same results as R/hllh.R).
Usage: python3 make_illustrations.py OUTDIR"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hllh as H

OD = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({"font.size": 13, "axes.labelsize": 14, "legend.fontsize": 12.5, "xtick.labelsize": 12.5,
                     "ytick.labelsize": 12.5, "axes.linewidth": 1.2, "axes.spines.top": False,
                     "axes.spines.right": False, "mathtext.fontset": "cm", "font.family": "DejaVu Sans"})
INK, RED, BLUE, GREEN, ORANGE = "#222222", "#c0392b", "#1f6fb2", "#1e8449", "#d35400"

n, a = 1000, 50
CPS = [200, 400, 520, 640, 740, 840]
JUMP = [0.3, 0.6, 0.8, 0.4, 0.5, 0.5]
SIGN = [1, -1, 1, -1, 1, -1]


def mean_profile(jumps=JUMP, signs=SIGN):
    mu = np.zeros(n); lev = 0.0
    for z, j, sg in zip(CPS, jumps, signs):
        lev += sg * j; mu[z:] = lev
    return mu


def pop_D(mu):
    i = np.arange(n - 2 * a + 1)
    cs = np.concatenate([[0], np.cumsum(mu)])
    return np.abs((cs[i + 2 * a] - cs[i + a]) - (cs[i + a] - cs[i])) / a


mu = mean_profile(); D = pop_D(mu); m = len(D) - a
s = 0.01
ridge = np.where(D[:m] > 1e-12, s, n * s)
T = (D[a:a + m] + ridge) / (D[:m] + ridge)

# ------------------------------------------------------------------ Figure: population profiles
fig, ax = plt.subplots(figsize=(10, 4.2), constrained_layout=True)
show = T <= 3
ax.plot(np.arange(m)[show], T[show], "o", ms=3.2, color=INK, label=r"$T_l(i)$")
ax.plot(np.arange(len(D)), D, color=RED, lw=2.4, label=r"$|D_l(i)|$")
ax.axhline(0.4, color=BLUE, lw=2.2, ls="--", label=r"threshold $d=0.4$")
for k, z in enumerate(CPS):
    ax.axvline(z, color=GREEN, lw=1.8, ls=":", label="change points" if k == 0 else None)
ax.set_xlim(0, n); ax.set_ylim(-0.05, 3.1)
ax.set_xlabel(r"time index $i$"); ax.set_ylabel("value")
ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.16), frameon=False)
fig.savefig(os.path.join(OD, "fig_population.pdf")); plt.close(fig)

# ------------------------------------------------------------------ Figure: one iteration of IDEA
cand = np.zeros(len(D), bool); cand[:m] = T < 0.4
j = int(np.argmax(np.where(cand, D, -np.inf)))
fig, ax = plt.subplots(figsize=(10, 4.4), constrained_layout=True)
ax.axvspan(j - a, j + a, color="#f2c4c4", alpha=0.6, lw=0, label=r"removed: $|i-i^*|\leq\alpha_n$")
ax.plot(np.arange(len(D))[cand], D[cand], "o", ms=4, color="#666666", label=r"$|D_l(i)|$, $i\in\mathcal{C}_l$ ($T_l(i)<d$)")
ax.plot([j], [D[j]], "^", ms=13, color=ORANGE, label=r"$i^*=\arg\max_{i\in\mathcal{C}_l}|D_l(i)|$")
ax.plot([j + a], [0], "o", ms=11, color=BLUE, clip_on=False, label=r"estimate $i^*+\alpha_n$")
ax.axvline(j, color=ORANGE, lw=2, ls=":"); ax.axvline(j + a, color=BLUE, lw=2, ls="--")
ax.annotate("", xy=(j + a, 0.12), xytext=(j, 0.12), arrowprops=dict(arrowstyle="->", lw=2, color="#6c3483"))
ax.text(j + a / 2, 0.15, r"$+\alpha_n$", ha="center", va="bottom", color="#6c3483", fontsize=14)
ax.text(j, D[j] + 0.04, f"$i^*={j}$", ha="center", va="bottom", color=ORANGE, fontsize=13)
ax.text(j + a + 6, 0.03, f"${j + a}$", ha="left", va="bottom", color=BLUE, fontsize=13)
ax.set_xlim(100, 880); ax.set_ylim(-0.02, 0.98)
ax.set_xlabel(r"time index $i$"); ax.set_ylabel(r"$|D_l(i)|$")
ax.legend(loc="upper right", frameon=False, fontsize=11.5)
fig.savefig(os.path.join(OD, "fig_idea_iteration.pdf")); plt.close(fig)

# ------------------------------------------------------------------ Figures: separation of two change points
def sep_fig(fname, zk):
    zp = 3.0  # z_{k-1}, alpha_n = 1
    fig, ax = plt.subplots(figsize=(5.0, 3.9), constrained_layout=True)
    ax.axis("off")
    top, bot, hgt = 1.55, 0.0, 1.0
    for y0 in (top, bot):
        ax.annotate("", xy=(zk + 0.6, y0), xytext=(-0.4, y0), arrowprops=dict(arrowstyle="-|>", lw=1.6, color=INK))
    tri = lambda c, y0: ([c - 1, c, c + 1], [y0, y0 + hgt, y0])
    for c in (zp - 1, zk - 1):
        ax.plot(*tri(c, top), color=INK, lw=2.2)
    for c in (zp - 2, zk - 2):
        ax.plot(*tri(c, bot), color=INK, lw=2.2)
    xs = sorted({zp - 3, zp - 2, zp - 1, zp, zk - 3, zk - 2, zk - 1, zk})
    for x in xs:
        if x != zp - 3 and not (zk - zp < 3 and x == zk - 3):
            ax.plot([x, x], [bot, top + (hgt if x in (zp - 1, zk - 1) else 0)], ls="--", lw=1.3, color="#555555")
    labels = {zp - 3: r"$z_{k-1,l}-3\alpha_n$", zp - 2: r"$z_{k-1,l}-2\alpha_n$", zp - 1: r"$z_{k-1,l}-\alpha_n$",
              zp: r"$z_{k-1,l}$", zk - 3: r"$z_{k,l}-3\alpha_n$", zk - 2: r"$z_{k,l}-2\alpha_n$",
              zk - 1: r"$z_{k,l}-\alpha_n$", zk: r"$z_{k,l}$"}
    shown = [x for x in xs if not (zk - zp < 3 and x == zk - 3)]
    for i, x in enumerate(shown):
        ax.text(x, bot - 0.08 - (0.2 if i % 2 else 0), labels[x], ha="center", va="top", fontsize=12.5)
    box = dict(fc="white", ec="none", pad=1.5)
    ax.text(-0.4, top + hgt + 0.05, r"$|D_l(i)|$", fontsize=14, va="bottom", bbox=box)
    ax.text(-0.4, bot + hgt + 0.15, r"$|D_l(i+\alpha_n)|$", fontsize=14, va="bottom", bbox=box, zorder=5)
    if zk - zp < 3:
        f = zk - zp - 2
        for x0, y0 in ((zp, top), (zp - 1, bot)):
            ax.annotate("", xy=(x0 + f, y0 + 0.1), xytext=(x0, y0 + 0.1), arrowprops=dict(arrowstyle="<->", lw=1.6, color=RED))
            ax.text(x0 + f / 2, y0 + 0.14, "$f$", ha="center", va="bottom", color=RED, fontsize=15)
    ax.set_xlim(-0.6, zk + 0.7); ax.set_ylim(-0.55, top + hgt + 0.3)
    fig.savefig(os.path.join(OD, fname)); plt.close(fig)


sep_fig("fig_sep_close.pdf", 5.5)   # 2 alpha_n < z_k - z_{k-1} < 3 alpha_n
sep_fig("fig_sep_far.pdf", 7.0)     # z_k - z_{k-1} >= 3 alpha_n

# ------------------------------------------------------------------ Figure: aggregation at the population level
rng = np.random.default_rng(2026)
p = 100
aff = rng.random((len(CPS), p)) < 0.5
fig, ax = plt.subplots(figsize=(10, 4.2), constrained_layout=True)
for k, z in enumerate(CPS):
    comps = np.flatnonzero(aff[k]) + 1
    ax.plot(np.full(len(comps), z), comps, "o", ms=4.5, color=BLUE, label="component-wise change points" if k == 0 else None, zorder=3)
    ax.axvline(z, color=RED, lw=2.4, label=r"HbAG estimates $\bar z_k$" if k == 0 else None, zorder=2)
ax.set_xlim(0, n); ax.set_ylim(0, p + 2)
ax.set_xlabel("time index"); ax.set_ylabel("component index")
ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.15), frameon=False)
fig.savefig(os.path.join(OD, "fig_hbag_population.pdf")); plt.close(fig)

# ------------------------------------------------------------------ Figure: aggregation at the sample level (full procedure)
rng = np.random.default_rng(7)
sig = 0.5
X = rng.normal(0, sig, (n, p))
aff = rng.random((len(CPS), p)) < 0.5
for k, z in enumerate(CPS):
    cols = np.flatnonzero(aff[k])
    X[z:, cols] += [0.3, 0.6, -0.8, 0.4, 0.5, -0.5][k]   # as described in Section 4.1
L = np.log(n * p)
first = lambda Y, sc: [H.idea_with_scale(Y[:, l], a, sc[l], 0.4, 2.0, L) for l in range(Y.shape[1])]
sc = H.residual_scale(X, a, first)
comp = H.idea_matrix(X, a, sc, logterm=L)
z1, _ = H.hbag(comp, a, 2)
lib = H.idea_matrix(X, a, sc, logterm=np.log(n))
R = H.residuals_from_estimates(X, lib)
W = H.sieve_window_counts(R, a, sc, B=100, kmax=12, seed=1)
extra, _ = H.stepdown_permutation(lib, a, n, z1, W, level=0.05)
extra = [z for z in extra if all(abs(z - s0) > a for s0 in z1)]
zfull = sorted(list(z1) + extra)
est1 = [np.array(c) + 1 for c in comp]          # 1-based: first observation of the new segment
pts = np.concatenate(est1)
print("HLLH (alpha = 50):", [round(z + 1, 1) for z in zfull], "second pass added", len(extra),
      "; component estimates:", len(pts), "; per change point:",
      [int(np.sum(np.abs(pts - z) <= a)) for z in CPS], "; true affected:", aff.sum(1).tolist())
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]), constrained_layout=True)
for l, e in enumerate(est1):
    ax1.plot(e, np.full(len(e), l + 1), "o", ms=4.5, color=BLUE, alpha=0.85, label="component-wise estimates" if l == 0 else None, zorder=3)
for k, z in enumerate(CPS):
    for ax in (ax1, ax2):
        ax.axvline(z, color=GREEN, lw=2.0, ls="--", label="change points" if (k == 0 and ax is ax1) else None, zorder=1)
for k, z in enumerate(zfull):
    ax1.axvline(z + 1, color=RED, lw=2.2, label=r"HLLH estimates $\bar z_k$" if k == 0 else None, zorder=2)
    ax2.plot([z + 1], [1.0], "v", ms=11, color=RED, transform=ax2.get_xaxis_transform(), clip_on=False, zorder=4)
ax1.set_ylabel("component index"); ax1.set_ylim(0, p + 2)
ax1.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.2), frameon=False)
ax2.hist(pts, bins=np.arange(0, n + 1, 5), color=BLUE, edgecolor="white", linewidth=0.6, zorder=3)
ax2.set_ylabel("count"); ax2.set_xlabel("time index"); ax2.set_xlim(0, n)
fig.savefig(os.path.join(OD, "fig_hbag_sample.pdf")); plt.close(fig)

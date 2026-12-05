"""Figure S3 of the Supplementary Material (fig_djia.pdf): DJIA absolute weekly returns.
Bars: number of stocks with a first-stage component-wise change point estimate in each quarter
(python/hllh.py, which gives the same component estimates as R/hllh.R).
Vertical lines: change points of HLLH, read from the R results (realdata_competitors.csv).
Usage: python3 make_fig_djia.py DJIA_weekly.csv realdata_competitors.csv OUTFILE"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hllh as H

data_csv, res_csv, out = sys.argv[1:4]
D = pd.read_csv(data_csv).sort_values("date").reset_index(drop=True)
dates = pd.to_datetime(D["date"])
X = np.abs(D.drop(columns="date").to_numpy(float))
_, comp = H.hllh(X, second_stage=False)
est = [dates[min(z, len(dates) - 1)] for c in comp for z in c]
q = pd.Series(1, index=pd.DatetimeIndex(est)).resample("QS").sum() if est else pd.Series(dtype=float)

R = pd.read_csv(res_csv)
cps = pd.to_datetime(R[(R["data"] == "DJIA absolute returns") & (R["method"] == "HLLH")]["date"])

plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(10, 3.2))
ax.bar(q.index, q.values, width=80, color="#1f6fb2", label="component-wise estimates (first stage)")
for i, c in enumerate(cps):
    ax.axvline(c, color="#c0392b", lw=1.6, label="HLLH change points" if i == 0 else None)
ax.set_xlim(dates.iloc[0], dates.iloc[-1])
ax.set_ylabel("number of stocks")
ax.yaxis.get_major_locator().set_params(integer=True)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(out)
print("quarters with estimates:", {str(k.date()): int(v) for k, v in q[q > 0].items()})
print("HLLH:", [str(c.date()) for c in cps])

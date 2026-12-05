"""Same statistics as R/check_generators.R for the Python generators.
Run from the top directory: python3 python/check_generators.py"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import studies as S  # noqa: E402
import designs_sec6 as DS  # noqa: E402

CASES = [("S1", "iid", "-", 250), ("S2", "ar1", "dense", 250), ("S2", "ma1", "sparse", 500),
         ("S3", "iid", "dense", 500), ("S1", "iid", "x2", 250), ("S1dep", "ar1", "x2", 250),
         ("null", "ma1", "-", 250),
         ("E2", "t3", "s5m2", 250), ("E3", "G-ar", "s5m2", 250), ("E4", "factor3", "s5m2", 250),
         ("E6", "mixed-ar", "s5m2", 500), ("E5", "bump-arG", "s5m2", 700)]
p, B = 30, 2000
rng = np.random.default_rng(123)
rows = []
for st, dep, case, n in CASES:
    S1 = 0.0; S2 = 0.0
    for b in range(B):
        if st.startswith("E"):
            X, _, _ = DS.gen_new(rng, n, p, dep, 5, 2.0)
        elif st == "null":
            X = S.noise(rng, n, p, 2, dep)
        elif st == "S1dep":
            X, _ = S.dependent_study1(rng, n, p, dep, int(case[1:]))
        else:
            mult = int(case[1:]) if case.startswith("x") else None
            mu, _ = S.mean_matrix(n, p, int(st[1]), case, mult)
            X = mu + S.noise(rng, n, p, int(st[1]), dep)
        S1 = S1 + X; S2 = S2 + X ** 2
    M = S1 / B; V = S2 / B - M ** 2
    cps = [60, 115, 180] if n == 250 else ([100, 200, 300, 400] if n == 500 else list(range(101, 602, 100)))
    bounds = [1] + cps + [n + 1]
    for k in range(len(bounds) - 1):
        idx = slice(bounds[k] - 1, bounds[k + 1] - 1)
        for j in range(p):
            rows.append(dict(design=f"{st} {dep} {case} {n}", segment=k + 1, component=j + 1,
                             mean=M[idx, j].mean(), var=V[idx, j].mean()))
os.makedirs("results_R", exist_ok=True)
with open("results_R/gen_check_py.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("written results_R/gen_check_py.csv")

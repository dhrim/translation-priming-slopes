"""Minimum and range of L2-L1 priming, and the envelope index."""
import numpy as np, pandas as pd
from paths import RES as H
s = pd.read_csv(f"{H}/cause_subj.csv.gz").dropna(subset=["P1c", "P2c"]); pt = pd.read_csv(f"{H}/cause_points.csv")
rows = []
for (c, j, g), x in s.groupby(["cell", "j", "g"]):
    if c == "B-B": lo, hi = x[x.delta >= 0.3], x[x.delta <= 0.002]
    else: lo, hi = x[x.w <= 0.08], x[x.w >= 0.98]
    if len(lo) < 30 or len(hi) < 30: continue
    rows.append({"cell": c, "j": j, "g": g, "m": lo.P2c.mean(), "top": hi.P2c.mean(), "P1_sat": lo.P1c.mean(), "P1_0": hi.P1c.mean(), "n_lo": len(lo), "n_hi": len(hi)})
fl = pd.DataFrame(rows); fl["D"] = fl.top - fl.m
print("minimum and range (cycles)"); print(fl.round(3).to_string())
d = pt.merge(fl, on=["cell", "j", "g"])
d["mu"] = d.T2c - d.m
d["bound"] = np.sqrt(np.clip(d.mu * (d.D - d.mu), 0, None))
d["ratio"] = d.T3c / d.bound
d.to_csv(f"{H}/cause_bound.csv", index=False)
print("\npoints above the envelope and distribution of the ratio")
for c, x in d.groupby("cell"):
    x = x[np.isfinite(x.ratio) & (x.bound > 0)]
    print(c, len(x), "above", round((x.ratio > 1).mean(), 3), "ratio quantiles (50, 90, 99, max)", np.round(np.quantile(x.ratio, [.5, .9, .99, 1]), 3))
print("\npoints in the box: largest T3c and envelope")
for c, x in d[(abs(d.T1 - 44) <= 3) & (abs(d.T2 - 11) <= 3)].groupby("cell"):
    k = x.T3c.idxmax(); print(c, len(x), "max T3c", round(x.T3c.max(), 3), "mu", round(x.loc[k, "mu"], 3), "D", round(x.loc[k, "D"], 3), "envelope", round(x.loc[k, "bound"], 3), "max envelope in box", round(x.bound.max(), 3))
print("\nB: mu and envelope by T1 (T2 11±3)")
x = d[(d.cell == "B-B") & (abs(d.T2 - 11) <= 3)]
print(x.groupby(pd.cut(x.T1, [0, 36, 40, 44, 47, 52, 70]), observed=False).agg(mu_med=("mu", "median"), bound_max=("bound", "max"), T3c_max=("T3c", "max")).round(3).to_string())

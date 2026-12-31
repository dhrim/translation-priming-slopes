"""The same analysis for B-R and B-I."""
import numpy as np, pandas as pd
from paths import RES as H
K = ["j", "cell", "g", "st", "beta"]
s = pd.read_csv(f"{H}/alt_subj.csv.gz"); e = pd.read_csv(f"{H}/alt_est.csv")

def seedstat(x):
    z = x.z_star.values; y2 = x.P2c.values; y1 = x.P1c.values; ok = ~np.isnan(y2) & ~np.isnan(y1)
    zc = z[ok] - z[ok].mean()
    return pd.Series({"T1c": y1[ok].mean(), "T2c": y2[ok].mean(), "T3c": (zc * y2[ok]).sum() / (zc ** 2).sum(),
                      "to1c": x.to1c.mean(), "to1r": x.to1r.mean(), "to2c": x.to2c.mean(), "to2r": x.to2r.mean()})
ps = s.groupby(K + ["seed"]).apply(seedstat).reset_index()
pt = ps.groupby(K).mean(numeric_only=True).drop(columns="seed").reset_index()
pt = pt.merge(e[K + ["T1", "T2", "T3"]], on=K, how="left")
print("points", len(pt), "| with T", pt.T1.notna().sum())

def strength(x, c): return x.delta if c == "B-R" else -x.gain
rows = []
for (c, j, g), x in s.dropna(subset=["P2c"]).groupby(["cell", "j", "g"]):
    st_ = strength(x, c); lo = x[st_ >= st_.quantile(.95)]
    hi = x[x.delta <= 0.002] if c == "B-R" else x[x.gain >= 0.98]
    if len(lo) < 30 or len(hi) < 30: continue
    rows.append({"cell": c, "j": j, "g": g, "m": lo.P2c.mean(), "top": hi.P2c.mean(), "P1_sat": lo.P1c.mean(), "P1_0": hi.P1c.mean(),
                 "to1c_sat": lo.to1c.mean(), "n_lo": len(lo), "n_hi": len(hi)})
fl = pd.DataFrame(rows); fl["D"] = fl.top - fl.m
print("\nminimum m and range D (cycles)"); print(fl.round(3).to_string())
d = pt.merge(fl[["cell", "j", "g", "m", "D"]], on=["cell", "j", "g"], how="left")
d["mu"] = d.T2c - d.m; d["bound"] = np.sqrt(np.clip(d.mu * (d.D - d.mu), 0, None)); d["ratio"] = d.T3c / d.bound
d.to_csv(f"{H}/alt_points.csv", index=False)

cs = pd.read_csv(f"{H}/cause_subj.csv.gz").dropna(subset=["P1c", "P2c"]); cs = cs[cs.cell == "B-B"]
bb = []
for (j, g), x in cs.groupby(["j", "g"]):
    lo = x[x.delta >= x.delta.quantile(.95)]; hi = x[x.delta <= 0.002]
    bb.append({"j": j, "g": g, "m": lo.P2c.mean(), "D": hi.P2c.mean() - lo.P2c.mean(), "to1c_sat": lo.to1c.mean()})
print("\nB-B minimum m and range D (same definition)"); print(pd.DataFrame(bb).round(3).to_string())

print("\npoints above the envelope (ratio > 1)")
for c, x in d.groupby("cell"):
    x = x[np.isfinite(x.ratio) & (x.bound > 0)]
    print(c, len(x), "above", int((x.ratio > 1).sum()), "ratio quantiles (50, 90, 99, max)", np.round(np.quantile(x.ratio, [.5, .9, .99, 1]), 3))

print("\npoints in the box (T1 44±3, T2 11±3) by error-rate criterion")
bbp = pd.read_csv(f"{H}/cause_points.csv"); bbp = bbp[bbp.cell == "B-B"]
for nm, x0 in (("B-B", bbp), ("B-R", d[d.cell == "B-R"]), ("B-I", d[d.cell == "B-I"])):
    box = x0[(abs(x0.T1 - 44) <= 3) & (abs(x0.T2 - 11) <= 3)]
    for cut in (1.0, 0.20, 0.10):
        b = box[box.to1c <= cut]
        if len(b) == 0: print(nm, f"error rate <= {cut}", "points 0"); continue
        k = b.T3c.idxmax()
        print(nm, f"error rate <= {cut}", "points", len(b), "| max T3c", round(b.T3c.max(), 3), "| min T3", round(b.T3.min(), 4),
              "| at T1", round(b.loc[k, "T1"], 1), "T2", round(b.loc[k, "T2"], 1), "to1c", round(b.loc[k, "to1c"], 3),
              "g", b.loc[k, "g"], "st", b.loc[k, "st"], "beta", b.loc[k, "beta"])

print("\ntrade-off: largest T3c and steepest T3 by T1 with T2 at 11±3 (error rate <= .10; _all = no criterion)")
bins = [0, 36, 40, 44, 47, 52, 70]
for nm, x0 in (("B-B", bbp), ("B-R", d[d.cell == "B-R"]), ("B-I", d[d.cell == "B-I"])):
    x = x0[abs(x0.T2 - 11) <= 3]; xa = x[x.to1c <= 0.10]
    a = xa.groupby(pd.cut(xa.T1, bins), observed=False).agg(n=("T3c", "size"), T3c_max=("T3c", "max"), T3_min=("T3", "min"))
    b = x.groupby(pd.cut(x.T1, bins), observed=False).agg(n_all=("T3c", "size"), T3c_max_all=("T3c", "max"), T3_min_all=("T3", "min"))
    print(nm); print(a.join(b).round(4).to_string())

print("\ndistribution of error rates over points")
for c, x in d.groupby("cell"):
    print(c, "share <= .10", round((x.to1c <= .10).mean(), 3), "share <= .20", round((x.to1c <= .20).mean(), 3), "quantiles (50, 90, max)", np.round(np.quantile(x.to1c.dropna(), [.5, .9, 1]), 3))

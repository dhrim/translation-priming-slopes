"""Point-level priming and slopes in cycles for B and S."""
import numpy as np, pandas as pd
from paths import RES as H
s = pd.read_csv(f"{H}/cause_subj.csv.gz")
K = ["j", "cell", "g", "st", "beta"]

def seedstat(x):
    z = x.z_star.values; y2 = x.P2c.values; y1 = x.P1c.values; ok = ~np.isnan(y2) & ~np.isnan(y1)
    zc = z[ok] - z[ok].mean()
    return pd.Series({"T1c": y1[ok].mean(), "T2c": y2[ok].mean(), "T3c": (zc * y2[ok]).sum() / (zc ** 2).sum(),
                      "S1c": (zc * y1[ok]).sum() / (zc ** 2).sum(),
                      "to1c": x.to1c.mean(), "to2c": x.to2c.mean(), "to1r": x.to1r.mean(), "to2r": x.to2r.mean()})
ps = s.groupby(K + ["seed"]).apply(seedstat).reset_index()
pt = ps.groupby(K).mean(numeric_only=True).drop(columns="seed").reset_index()
mp = pd.read_csv(f"{H}/map.csv"); pt = pt.merge(mp[K + ["T1", "T2", "T3"]], on=K, how="inner")
pt.to_csv(f"{H}/cause_points.csv", index=False)
print("points", len(pt))
print("\n(A) correlations between ms and cycle units across points")
for c, d in pt.groupby("cell"):
    print(c, "corr(T3 ms OrderNorm, T3c cycles/z*) =", round(d[["T3", "T3c"]].corr().iloc[0, 1], 3),
          "| corr(T1, T1c) =", round(d[["T1", "T1c"]].corr().iloc[0, 1], 3), "| corr(T2, T2c) =", round(d[["T2", "T2c"]].corr().iloc[0, 1], 3))
print("\n(B) steepest slope by T1 with T2 at 11±3 ms: T3 (ms scale) and T3c (cycles)")
bins = [0, 30, 36, 40, 44, 47, 52, 70]
for c, d in pt.groupby("cell"):
    d = d[abs(d.T2 - 11) <= 3]
    g = d.groupby(pd.cut(d.T1, bins), observed=False).agg(n=("T3", "size"), T3_min=("T3", "min"), T3c_max=("T3c", "max"))
    print(c, len(d)); print(g.round(4).to_string())
print("\n(B') largest T3c by T1c with T2c in the range of the B points in the box")
ref = pt[(pt.cell == "B-B") & (abs(pt.T1 - 44) <= 3) & (abs(pt.T2 - 11) <= 3)]
lo, hi = ref.T2c.min(), ref.T2c.max(); print("T2c range", round(lo, 3), round(hi, 3))
q = np.quantile(pt[pt.cell == "B-B"].T1c, [0, .2, .4, .6, .8, 1])
for c, d in pt.groupby("cell"):
    d = d[(d.T2c >= lo) & (d.T2c <= hi)]
    print(c, len(d)); print(d.groupby(pd.cut(d.T1c, q), observed=False).T3c.agg(["size", "max"]).round(4).to_string())
print("\n(C) error rates by direction and prime type")
for nm, d in (("B in box", ref), ("B all", pt[pt.cell == "B-B"]), ("S all", pt[pt.cell == "S-B"])):
    print(nm, d[["to1c", "to1r", "to2c", "to2r"]].agg(["mean", "max"]).round(4).to_string().replace("\n", " | "))
print("\n(D) participant-level priming in cycles by strength")
for c, col, gg in (("B-B", "delta", 2.25), ("B-B", "delta", 1.75), ("S-B", "w", 5.0)):
    x = s[(s.cell == c) & (s.g == gg)].dropna(subset=["P1c", "P2c"])
    b = pd.qcut(x[col], 8, duplicates="drop")
    print(c, "g", gg); print(x.groupby(b, observed=False)[["P1c", "P2c"]].mean().round(3).T.to_string())

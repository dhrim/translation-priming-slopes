"""Range of L1-L2 slopes with both priming effects matched."""
import sys, os, json, math
import explore_map as em
from paths import WORK, RES
import numpy as np, pandas as pd

def slopes(d):
    try: s = json.load(open(f"{d}/summary.json"))["slope"]
    except Exception: return None
    return (s["slope_L2toL1"], s["slope_L1toL2"]) if "slope_L1toL2" in s and "slope_L2toL1" in s else None

def stat(root, nroot, r, cell, seeds):
    X = []
    for sd in seeds:
        y = slopes(em.d_of(root, int(r.j), cell, r.g, r.st, r.beta, sd)); n = slopes(em.n_of(nroot, int(r.j), r.g, sd))
        if y and n: X.append([y[0] - n[0], y[1] - n[1], (y[1] - n[1]) - (y[0] - n[0])])
    X = np.array(X); o = {"n": len(X)}
    if len(X) > 1:
        for i, k in enumerate(("T3x", "S12", "DIF")): o[k] = X[:, i].mean(); o["se_" + k] = X[:, i].std(ddof=1) / math.sqrt(len(X))
    return o

def included(r): return all(abs(r[t] - c) + 1.96 * r["mcse_" + t] <= 3 for t, c in (("T1", 44), ("T2", 11)))

rows = []
b = pd.read_csv(f"{RES}/border.csv").assign(cell="B-B"); c = pd.read_csv(f"{RES}/confirm.csv"); c = c[c.target == "main_44_11"]
a = pd.read_csv(f"{RES}/confirm_alt.csv").assign(cell="B-R")
for D, root in ((b, em.CONF), (c, em.CONF), (a, f"{WORK}/alternatives/confirm")):
    for _, r in D.iterrows():
        rows.append({"cell": r.cell, "j": r.j, "g": r.g, "st": r.st, "beta": r.beta, "T1": r.T1, "T2": r.T2, "T3": r.T3,
                     "to1c": r.get("to1c", 0.0), "inc": included(r), **stat(root, em.CONF, r, r.cell, em.fresh(int(r.j)))})
F = pd.DataFrame(rows).drop_duplicates(["cell", "j", "g", "st", "beta"]); F.to_csv(f"{RES}/s12_reach_fresh.csv", index=False)
P = pd.read_csv(f"{RES}/points.csv"); rows = []
for _, r in P.iterrows():
    root = f"{WORK}/alternatives/alt" if r.cell == "B-R" else em.MAP
    rows.append({**r[["cell", "j", "g", "st", "beta", "T1", "T2", "T3"]].to_dict(), **stat(root, em.MAP, r, r.cell, em.sel(int(r.j)))})
G = pd.DataFrame(rows); G.to_csv(f"{RES}/s12_reach_sel.csv", index=False)

def show(name, D):
    print("==", name)
    for cl, d in D.groupby("cell"):
        d = d.dropna(subset=["S12"]); print(cl, "points", len(d), "seeds", d.n.min(), "| max T3 difference %.5f" % (d.T3x - d.T3).abs().max(),
            "| S12 %.4f ~ %.4f mean %.4f max SE %.4f" % (d.S12.min(), d.S12.max(), d.S12.mean(), d.se_S12.max()),
            "| difference (L1-L2 minus L2-L1) %.4f ~ %.4f" % (d.DIF.min(), d.DIF.max()))
inc = F[F.inc & ~((F.cell == "B-R") & (F.to1c > .10))]
show("40 new seeds, inside", inc); show("6 selection seeds, all points in box", G)
print(inc[inc.cell == "S-B"].round(4).to_string()); print(G[G.cell == "S-B"].round(4).to_string())
print("REACH_DONE")

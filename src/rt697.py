"""Sensitivity to a control RT of 697 ms.
Usage: python rt697.py prep | est"""
import sys, os, json, math
import explore_map as em
from paths import WORK, RES
import numpy as np, pandas as pd
from multiprocessing import Pool

NEW = 697.0
BOX = {"T1": 44.0, "T2": 11.0}
SRC = {"main": f"{WORK}/calibration/extra/confirm", "alt": f"{WORK}/alternatives/confirm"}
DST = {"main": f"{WORK}/checks/rt697/main", "alt": f"{WORK}/checks/rt697/alt"}

def points():
    cf = pd.read_csv(f"{RES}/confirm.csv"); cf = cf[cf.target == "main_44_11"]
    bd = pd.read_csv(f"{RES}/border.csv").assign(cell="B-B")
    al = pd.read_csv(f"{RES}/confirm_alt.csv").assign(cell="B-R")
    c = ["j", "cell", "g", "st", "beta"]
    m = pd.concat([cf[c], bd[c]]).drop_duplicates()
    return [("main", *r) for r in m.itertuples(index=False)] + [("alt", *r) for r in al[c].itertuples(index=False)]

def pairs():
    out = {}
    for src, j, c, g, st, be in points():
        for sd in em.fresh(j):
            out[em.d_of(DST[src], j, c, g, st, be, sd)] = em.d_of(SRC[src], j, c, g, st, be, sd)
            out[em.n_of(DST["main"], j, g, sd)] = em.n_of(SRC["main"], j, g, sd)
    return out

def conv(a):
    d, s = a
    if not os.path.exists(f"{s}/trials.csv"): return "missing " + s
    m = json.load(open(f"{s}/meta.json")); t = pd.read_csv(f"{s}/trials.csv", keep_default_na=False, na_values=["", "nan"])
    old = m["a0"]; new = old + (NEW - m["rt_mean_target"]) * math.exp(-m["sigma2"] / 2)
    t["rt_ms"] = t.rt_ms * (new + m["b"] * t.ct) / (old + m["b"] * t.ct)
    ok = t.status != "error"
    t.loc[ok, "status"] = np.where(t.rt_ms[ok].between(m["rt_min"], m["rt_max"]), "ok", "rt_out")
    os.makedirs(d, exist_ok=True); t.to_csv(f"{d}/trials.csv", index=False)
    m.update(a0=new, rt_mean_target=NEW); json.dump(m, open(f"{d}/meta.json", "w"), indent=1)

def klass(r):
    lo = {k: abs(r[k] - v) + 1.96 * r["mcse_" + k] for k, v in BOX.items()}
    hi = {k: abs(r[k] - v) - 1.96 * r["mcse_" + k] for k, v in BOX.items()}
    return "include" if max(lo.values()) <= 3 else ("exclude" if max(hi.values()) > 3 else "borderline")

def one(p):
    src, j, c, g, st, be = p; row = dict(j=j, cell=c, g=g, st=st, beta=be)
    for tag, R in (("703", SRC), ("697", DST)):
        r = em.summ(em.seedrows(R[src], R["main"], j, c, g, st, be, em.fresh(j)))
        row.update({f"{k}_{tag}": v for k, v in r.items()}); row[f"class_{tag}"] = klass(r)
    if c == "B-R":
        f = []
        for sd in em.fresh(j):
            t = pd.read_csv(f"{em.d_of(SRC[src], j, c, g, st, be, sd)}/trials.csv", usecols=["dir", "prime_type", "ct"])
            f.append(t[(t.dir == "L1toL2") & (t.prime_type == "control")].ct.isna().mean())
        row["to1c"] = float(np.mean(f))
    return row

if __name__ == "__main__":
    if sys.argv[1] == "prep":
        P = pairs()
        with Pool(24) as pool: bad = [x for x in pool.imap_unordered(conv, P.items(), 20) if x]
        open(f"{WORK}/checks/rt697/runs.txt", "w").write("\n".join(P) + "\n")
        print("POINTS", len(points()), "RUNS", len(P), "MISSING", len(bad), bad[:3])
    else:
        with Pool(24) as pool: d = pd.DataFrame(pool.map(one, points()))
        d.to_csv(f"{RES}/rt697_points.csv", index=False)
        print("R min", d.R_703.min(), d.R_697.min())
        for k in ("T1", "T2", "T3"): print(k, "max |697-703|", (d[f"{k}_697"] - d[f"{k}_703"]).abs().max())
        d["grp"] = np.where(d.cell == "B-R", np.where(d.to1c <= .10, "B-R<=.10", np.where(d.to1c <= .20, "B-R<=.20", "B-R>.20")), d.cell)
        for grp, x in d.groupby("grp"):
            print(grp, "n", len(x), "class changed", int((x.class_703 != x.class_697).sum()))
            for tag in ("703", "697"):
                i = x[x[f"class_{tag}"] == "include"]
                print("  ", tag, "include", len(i), "T3", round(i[f"T3_{tag}"].min(), 4), round(i[f"T3_{tag}"].max(), 4))
        print("EST_DONE")

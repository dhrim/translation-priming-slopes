"""L1-L2 priming by strength of the deficit."""
import glob
import numpy as np, pandas as pd
import disc
from paths import RES
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

P = disc.load_points().set_index("pid")
for size in ("s30_16", "s100_16", "s100_48"):
    D0 = pd.read_csv(f"{RES}/feats_{size}.csv"); cols = disc.FEATS["F3"]
    for other in ("B-B", "B-R"):
        D = D0[D0.cell.isin([other, "S-B"])].reset_index(drop=True); y = (D.cell == "S-B").astype(int).values; ok = np.zeros(len(D))
        for s in range(20):
            rng = np.random.default_rng(s); fold = {}
            for _, g in D.groupby("cell"):
                ps = g.pid.unique(); fold.update(zip(ps, rng.permutation(len(ps)) % 5))
            f = D.pid.map(fold).values
            for k in range(5):
                m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced")).fit(D.loc[f != k, cols], y[f != k])
                ok[f == k] += m.predict(D.loc[f == k, cols]) == y[f == k]
        ok = ok / 20; st = D.pid.map(P.st).values; b = ok[y == 0].mean(); lo = ok[(y == 1) & (st == .5)].mean(); hi = ok[(y == 1) & (st < .5)].mean()
        print(f"{size} {other} B side {b:.3f} | S(.5) {lo:.3f} BA {(b + lo) / 2:.3f} | S(<=.375) {hi:.3f} BA {(b + hi) / 2:.3f}")

rows = []
for cell, col in (("B-B", "delta"), ("S-B", "w"), ("B-R", "delta")):
    for d in sorted(glob.glob(f"{disc.ROOT}/sim/s100_48/p*_{cell}/r0[0-3]")):
        pid = int(d.split("/")[-2][1:4])
        t = pd.read_csv(f"{d}/trials.csv.gz", usecols=["subj", "delta", "w", "dir", "prime_type", "ct"]); t = t[(t.dir == "L1toL2") & t.ct.notna()]
        g = t.groupby(["subj", col, "prime_type"]).ct.mean().unstack("prime_type").reset_index()
        rows.append(pd.DataFrame({"cell": cell, "g": P.g[pid], "x": g[col], "ctrl": g["control"], "P1": g["control"] - g["related"]}))
R = pd.concat(rows); R.to_csv(f"{RES}/why_sign.csv", index=False)
for cell, bins in (("B-B", [-.001, .025, .075, .125, .175, .25, 1]), ("B-R", [-.001, .025, .075, .125, .175, .25, 1]), ("S-B", [0, .15, .3, .45, .6, .75, .9, 1.001])):
    r = R[R.cell == cell]; r = r.assign(b=pd.cut(r.x, bins))
    print(cell); print(r.groupby(["g", "b"], observed=True).agg(n=("P1", "size"), P1=("P1", "mean"), se=("P1", "sem"), ctrl=("ctrl", "mean")).round(3).to_string())
print("WHY_DONE")

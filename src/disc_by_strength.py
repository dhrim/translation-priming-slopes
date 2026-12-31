"""Points matching both human slopes; proportion correct by strength.
Usage: python disc_by_strength.py <size...>"""
import sys
import numpy as np, pandas as pd
import disc
from paths import RES
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

F = pd.read_csv(f"{RES}/s12_reach_fresh.csv"); F = F[F.inc & ~((F.cell == "B-R") & (F.to1c > .10))]
h = (abs(F.T3 + .0190) <= .0127) & (abs(F.S12 - .0198) <= .0128); hd = abs(F.DIF - .0389) <= .0179
for c in ("B-B", "B-R", "S-B"):
    k = F.cell == c
    print(c, "inside", k.sum(), "| both slopes within 1 SE", (k & h).sum(), "| difference within 1 SE", (k & hd).sum())
    print(F[k & h].sort_values("T3")[["j", "g", "st", "beta", "T1", "T2", "T3", "S12", "DIF"]].round(4).head(4).to_string())

P = disc.load_points().set_index("pid")
for size in sys.argv[1:]:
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
        D["ok"] = ok / 20; D["st"] = D.pid.map(P.st)
        print("==", size, other, "vs S: proportion correct by strength (points)")
        for (c, st), g in D.groupby(["cell", "st"]): print(c, st, round(g.ok.mean(), 3), g.pid.nunique(), "T3 %.4f S12 %.4f" % (g["T3"].mean(), g["S12"].mean()))
print("EXTRA_DONE")

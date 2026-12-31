"""Classification of the generating implementation (Table 4).
Usage: python disc.py points | jobs <size> <n> | collect <size> | cls <size...> | status <size...>"""
import sys, os, json, math, gzip, glob
import calibration
from paths import WORK, RES
import numpy as np, pandas as pd

ROOT = f"{WORK}/classification"
SIZES = {"s30_16": (30, 16), "s100_16": (100, 16), "s100_48": (100, 48)}
SIDX = {k: i for i, k in enumerate(SIZES)}
ARG = {"B-B": "--delta0", "S-B": "--w0", "B-R": "--delta0"}
K = 1

def points():
    mp = pd.read_csv(f"{RES}/map.csv").dropna(subset=["T1", "T2", "T3"])
    box = lambda d: d[(abs(d.T1 - 44) <= 3) & (abs(d.T2 - 11) <= 3)]
    a = box(mp[mp.cell.isin(["B-B", "S-B"])])[["j", "cell", "g", "st", "beta", "T1", "T2", "T3"]]
    al = pd.read_csv(f"{RES}/alt_points.csv")
    b = box(al[al.cell == "B-R"]); b = b[b.to1c <= 0.10][["j", "cell", "g", "st", "beta", "T1", "T2", "T3"]]
    P = pd.concat([a, b], ignore_index=True).sort_values(["cell", "j", "g", "st", "beta"]).reset_index(drop=True)
    P["pid"] = range(len(P)); P.to_csv(f"{RES}/points.csv", index=False); return P

def load_points(): return pd.read_csv(f"{RES}/points.csv")
def sdir(size, r, rep): return f"{ROOT}/sim/{size}/p{int(r.pid):03d}_{r.cell}/r{rep:02d}"
def seed(size, r, rep): return 7_000_000 + 100_000 * SIDX[size] + 100 * int(r.pid) + rep
def reps(P, cell, npm): return int(math.ceil(npm / max(1, (P.cell == cell).sum())))

def jobs(size, npm):
    P = load_points(); S = calibration.S_of(K); n, m0 = SIZES[size]; L = {"bs": [], "br": []}
    for _, r in P.iterrows():
        for rep in range(reps(P, r.cell, npm)):
            d = sdir(size, r, rep)
            if os.path.exists(f"{d}/feat.json") or os.path.exists(f"{d}/FAILED"): continue
            a = f"--cell {r.cell} {ARG[r.cell]} {calibration.fmt(r.st)} --beta {calibration.fmt(r.beta)} --g {calibration.fmt(r.g)}"
            L["br" if r.cell == "B-R" else "bs"].append(f"sim {d} {calibration.common(S[int(r.j)], n, m0)} {a} --seed {seed(size, r, rep)}")
    for k, v in L.items():
        open(f"{ROOT}/jobs_{size}_{k}.txt", "w").write("\n".join(v) + ("\n" if v else ""))
        print(k, len(v))

def errs(d):
    f = f"{d}/trials.csv.gz"
    if not os.path.exists(f): return {}
    t = pd.read_csv(f, usecols=["dir", "status"])
    return {f"err_{dr}": float((g.status == "error").mean()) for dr, g in t.groupby("dir")}

def collect(size):
    P = load_points(); rows = []
    for _, r in P.iterrows():
        for d in sorted(glob.glob(f"{ROOT}/sim/{size}/p{int(r.pid):03d}_{r.cell}/r*")):
            if not os.path.exists(f"{d}/feat.json"): continue
            f = json.load(open(f"{d}/feat.json")); lin, quad = f.get("lin", {}), f.get("quad", {})
            if "p2:z" not in lin or "p2:z2" not in quad: continue
            rows.append({"pid": int(r.pid), "cell": r.cell, "j": int(r.j), "g": r.g, "st": r.st, "beta": r.beta,
                         "T1": f["D1_L1toL2"], "T2": f["D1_L2toL1"], "T3": lin["p2:z"], "S12": lin["p1:z"],
                         "Q21": quad["p2:z2"], "Q12": quad["p1:z2"], "fallback": f.get("fallback"), **errs(d)})
    D = pd.DataFrame(rows); D.to_csv(f"{RES}/feats_{size}.csv", index=False); print("COLLECT", size, len(D))

FEATS = {"F1": ["T3"], "F2": ["T3", "T1", "T2"], "F3": ["T3", "T1", "T2", "S12"],
         "F4": ["T3", "T1", "T2", "S12", "err_L1toL2", "err_L2toL1"],
         "F3Q": ["T3", "T1", "T2", "S12", "Q21", "Q12"],
         "F5": ["T3", "T1", "T2", "S12", "err_L1toL2", "err_L2toL1", "Q21", "Q12"]}

def ba_cv(D, cols, nfold=5, rng=None):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    rng = rng or np.random.default_rng(0); fold = {}
    for _, g in D.groupby("cell"):
        ps = g.pid.unique(); fold.update(zip(ps, rng.permutation(len(ps)) % nfold))
    D = D.dropna(subset=cols); y = (D.cell == "S-B").astype(int).values; X = D[cols].values
    f = D.pid.map(fold).values; pred = np.zeros(len(D))
    for k in range(nfold):
        tr, te = f != k, f == k
        if len(set(y[tr])) < 2 or te.sum() == 0: continue
        m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced")).fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return 0.5 * ((pred[y == 1] == 1).mean() + (pred[y == 0] == 0).mean())

def cls(sizes):
    out = {}
    for size in sizes:
        D0 = pd.read_csv(f"{RES}/feats_{size}.csv")
        for comp, other in (("B_vs_S", "B-B"), ("BR_vs_S", "B-R")):
            D = D0[D0.cell.isin([other, "S-B"])]
            if D.cell.nunique() < 2: continue
            for fn, cols in FEATS.items():
                cols = [c for c in cols if c in D.columns]
                est = float(np.mean([ba_cv(D, cols, rng=np.random.default_rng(s)) for s in range(20)]))
                by = {p: g for p, g in D.groupby("pid")}
                bs = []
                rng = np.random.default_rng(1)
                for b in range(1000):
                    pick = []
                    for c in (other, "S-B"):
                        ps = D[D.cell == c].pid.unique(); pick += list(rng.choice(ps, len(ps), replace=True))
                    Db = pd.concat([by[p] for p in pick], ignore_index=True)
                    bs.append(ba_cv(Db, cols, rng=np.random.default_rng(b + 10)))
                out[f"{size}|{comp}|{fn}"] = {"BA": est, "lo": float(np.percentile(bs, 2.5)), "hi": float(np.percentile(bs, 97.5)),
                                             "n_B": int((D.cell == other).sum()), "n_S": int((D.cell == "S-B").sum())}
                print(size, comp, fn, round(est, 3), out[f"{size}|{comp}|{fn}"]["lo"], out[f"{size}|{comp}|{fn}"]["hi"])
            for c in FEATS["F5"]:
                if c not in D.columns: continue
                a, s = D[D.cell == other][c].dropna(), D[D.cell == "S-B"][c].dropna()
                sp = math.sqrt((a.var() + s.var()) / 2) if len(a) > 1 and len(s) > 1 else float("nan")
                out[f"{size}|{comp}|d_{c}"] = {"mean_B": a.mean(), "mean_S": s.mean(), "d": (s.mean() - a.mean()) / sp if sp else float("nan")}
    json.dump(out, open(f"{RES}/cls.json", "w"), indent=1, default=float); print("CLS_DONE", len(out))

def status(sizes):
    tot = done = fail = 0
    for size in sizes:
        for k in ("bs", "br"):
            f = f"{ROOT}/jobs_{size}_{k}.txt"
            if not os.path.exists(f): continue
            for l in open(f):
                if not l.strip(): continue
                d = l.split()[1]; tot += 1; done += os.path.exists(f"{d}/feat.json"); fail += os.path.exists(f"{d}/FAILED")
    print(f"fail {fail}"); print(f"{done + fail}/{tot}")

if __name__ == "__main__":
    os.makedirs(ROOT, exist_ok=True); c = sys.argv[1]
    if c == "points": P = points(); print(P.groupby("cell").size().to_dict())
    elif c == "jobs": jobs(sys.argv[2], int(sys.argv[3]))
    elif c == "collect": collect(sys.argv[2])
    elif c == "cls": cls(sys.argv[2:])
    elif c == "status": status(sys.argv[2:])

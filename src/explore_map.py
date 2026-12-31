"""Map of the reachable region and new-seed measurement.
Usage: python explore_map.py jobs1 <jobs.txt> | est1 <map.csv> | jobs2 <targets.json> <jobs.txt> | est2 <targets.json> <confirm.csv>"""
import sys, os, json, math
import calibration
from paths import WORK, RES
import numpy as np, pandas as pd

K = 1; JS = calibration.jlist(K)[:3]
GRID = {"B-B": ([1.0, 1.25, 1.75, 2.25, 3.0], [0.025, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4], [0.5, 1.0, 2.0, 4.0, 6.0]),
        "S-B": ([1.0, 2.0, 3.0, 5.0, 8.0], [0.125, 0.25, 0.375, 0.5, 0.625, 0.75], [0.125, 0.25, 0.5, 1.0, 2.0, 4.0])}
EX = f"{WORK}/calibration/extra"; MAP = f"{EX}/map"; CONF = f"{EX}/confirm"; NULL = f"{EX}/null"
NSD = 6
def sel(j): return list(calibration.sel_seeds(j))[:NSD]
def fresh(j): return list(calibration.judge_seeds(j)) + list(calibration.main_seeds(j))
def map_pts(): return [(j, c, g, st, be) for c, (G, ST, BE) in GRID.items() for j in JS for g in G for st in ST for be in BE]
def gs_all(): return sorted({g for G, _, _ in GRID.values() for g in G})
def d_of(root, j, c, g, st, be, sd): return f"{root}/{calibration.pname(j, c, g, st, be)}/s{sd}"
def n_of(root, j, g, sd): return f"{root}/{calibration.nname(j, g)}/s{sd}"
def line(d, j, a, sd, S): return f"cal {d} {calibration.common(S[j])} {a} --seed {sd}"
def todo(d): return not (os.path.exists(f"{d}/summary.json") or os.path.exists(f"{d}/FAILED"))

def null_pts():
    L = calibration.locked(K)["locked"]; out = []
    for j in JS:
        for c, g in (("B-B", calibration.GB), ("S-B", calibration.GS)):
            p = L[f"{j}|{c}|{calibration.fmt(g)}"]; out.append((j, c, g, p["st"], 0.0))
    return out

def seedrows(root, nroot, j, c, g, st, be, seeds):
    xs = []
    for sd in seeds:
        y = calibration.rb(d_of(root, j, c, g, st, be, sd)); n = calibration.read(n_of(nroot, j, g, sd))
        if y and n: xs.append([y["T1"], y["T2"], y["T3raw"] - n["T3"]])
    return np.array(xs)
def summ(X):
    r = {"R": len(X)}
    if len(X) >= 2:
        for i, t in enumerate(calibration.T): r[t] = X[:, i].mean(); r["mcse_" + t] = X[:, i].std(ddof=1) / math.sqrt(len(X))
    return r

def candidates(tg, mp):
    out = []
    for (c, j), d in mp.groupby(["cell", "j"]):
        m = d[(abs(d.T1 - tg["T1"]) <= 3) & (abs(d.T2 - tg["T2"]) <= 3)].sort_values("T3")
        if len(m) == 0: continue
        pick = pd.concat([m.head(2), m.tail(2)]).drop_duplicates(["g", "st", "beta"])
        for _, r in pick.iterrows(): out.append((int(j), c, float(r.g), float(r.st), float(r.beta)))
    return out
def load_map():
    mp = pd.read_csv(f"{RES}/map.csv")
    g2 = f"{os.path.dirname(EX)}/fine_search/est.csv"
    if os.path.exists(g2): mp = pd.concat([mp, pd.read_csv(g2).assign(cell="B-B")], ignore_index=True)
    return mp.dropna(subset=["T1", "T2", "T3"])

if __name__ == "__main__":
    cmd = sys.argv[1]; S = calibration.S_of(K)
    if cmd == "jobs1":
        L = []
        for j in JS:
            for g in gs_all():
                for sd in sel(j):
                    d = n_of(MAP, j, g, sd)
                    if todo(d): L.append(line(d, j, f"--cell N --g {calibration.fmt(g)}", sd, S))
        for j, c, g, st, be in map_pts():
            for sd in sel(j):
                d = d_of(MAP, j, c, g, st, be, sd)
                if todo(d): L.append(line(d, j, calibration.pargs(c, g, st, be), sd, S))
        for j, c, g, st, be in null_pts():
            for sd in fresh(j):
                for d, a in ((d_of(NULL, j, c, g, st, be, sd), calibration.pargs(c, g, st, be)), (n_of(NULL, j, g, sd), f"--cell N --g {calibration.fmt(g)}")):
                    if todo(d): L.append(line(d, j, a, sd, S))
        L = list(dict.fromkeys(L)); open(sys.argv[2], "w").write("\n".join(L) + "\n"); print("JOBS1", len(L))
    elif cmd == "est1":
        rows = []
        for j, c, g, st, be in map_pts():
            rows.append({"j": j, "cell": c, "g": g, "st": st, "beta": be, **summ(seedrows(MAP, MAP, j, c, g, st, be, sel(j)))})
        for j, c, g, st, be in null_pts():
            X = seedrows(NULL, NULL, j, c, g, st, be, fresh(j))
            ps = [json.load(open(f"{d_of(NULL, j, c, g, st, be, sd)}/summary.json"))["slope"] for sd in fresh(j) if os.path.exists(f"{d_of(NULL, j, c, g, st, be, sd)}/summary.json")]
            rows.append({"j": j, "cell": c + "_null", "g": g, "st": st, "beta": 0.0, **summ(X),
                         "R2_rate": np.mean([s["slope_L2toL1"] < 0 and s["p_L2toL1"] < .05 for s in ps if "p_L2toL1" in s]),
                         "pos_rate": np.mean([s["slope_L2toL1"] > 0 and s["p_L2toL1"] < .05 for s in ps if "p_L2toL1" in s])})
        pd.DataFrame(rows).to_csv(sys.argv[2], index=False); print("EST1_DONE", len(rows))
    elif cmd == "jobs2":
        tgs = json.load(open(sys.argv[2])); mp = load_map(); L = []
        for tg in tgs:
            for j, c, g, st, be in candidates(tg, mp):
                for sd in fresh(j):
                    for d, a in ((d_of(CONF, j, c, g, st, be, sd), calibration.pargs(c, g, st, be)), (n_of(CONF, j, g, sd), f"--cell N --g {calibration.fmt(g)}")):
                        if todo(d): L.append(line(d, j, a, sd, S))
        L = list(dict.fromkeys(L)); open(sys.argv[3], "w").write("\n".join(L) + "\n"); print("JOBS2", len(L))
    elif cmd == "est2":
        tgs = json.load(open(sys.argv[2])); mp = load_map(); rows = []
        for tg in tgs:
            for j, c, g, st, be in candidates(tg, mp):
                sm = mp[(mp.cell == c) & (mp.j == j) & np.isclose(mp.g, g) & np.isclose(mp.st, st) & np.isclose(mp.beta, be)].iloc[0]
                r = summ(seedrows(CONF, CONF, j, c, g, st, be, fresh(j)))
                rows.append({"target": tg["name"], "j": j, "cell": c, "g": g, "st": st, "beta": be, "sel_T3": sm.T3, **r,
                             "in_T1T2": bool(r.get("T1") is not None and abs(r["T1"] - tg["T1"]) <= 3 and abs(r["T2"] - tg["T2"]) <= 3)})
        pd.DataFrame(rows).to_csv(sys.argv[3], index=False); print("EST2_DONE", len(rows))

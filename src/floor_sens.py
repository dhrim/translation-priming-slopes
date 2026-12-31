"""Sensitivity of B-R to the activation floor.
Usage: python floor_sens.py jobs | est"""
import sys, os
import calibration, explore_map as em
from paths import WORK, RES
import pandas as pd

C = f"{WORK}/checks/floor"
NEW = {"-0.3": f"{C}/f0.3", "-0.5": f"{C}/f0.5"}
ALL = {"-0.2": (f"{em.EX}/map", "B-B"), "-0.3": (NEW["-0.3"], "B-R"), "-0.4": (f"{WORK}/alternatives/alt", "B-R"), "-0.5": (NEW["-0.5"], "B-R")}
PTS = [(j, g, st, be) for j in em.JS for g in (1.75, 2.25) for st in (.05, .1, .15, .2, .3, .4) for be in (.5, 1., 2., 4., 6.)]

def to1c(d):
    try: t = pd.read_csv(f"{d}/trials.csv", usecols=["dir", "prime_type", "ct"])
    except FileNotFoundError: return float("nan")
    return t[(t.dir == "L1toL2") & (t.prime_type == "control")].ct.isna().mean()

if sys.argv[1] == "jobs":
    S = calibration.S_of(em.K)
    for f, root in NEW.items():
        L = []
        for j, g, st, be in PTS:
            for sd in em.sel(j):
                d = em.d_of(root, j, "B-R", g, st, be, sd)
                if em.todo(d): L.append(em.line(d, j, f"--cell B-R --floor {f} --delta0 {calibration.fmt(st)} --beta {calibration.fmt(be)} --g {calibration.fmt(g)}", sd, S))
        open(f"{C}/jobs_{f[1:]}.txt", "w").write("\n".join(L) + "\n"); print("JOBS", f, len(L))
else:
    rows = []
    for f, (root, c) in ALL.items():
        for j, g, st, be in PTS:
            r = em.summ(em.seedrows(root, f"{em.EX}/map", j, c, g, st, be, em.sel(j)))
            t = [to1c(em.d_of(root, j, c, g, st, be, sd)) for sd in em.sel(j)]
            rows.append(dict(floor=float(f), j=j, g=g, st=st, beta=be, **r, to1c=pd.Series(t).mean()))
    d = pd.DataFrame(rows); d.to_csv(f"{RES}/floor_points.csv", index=False)
    for f, x in d.groupby("floor", sort=False):
        b = x[((x.T1 - 44).abs() <= 3) & ((x.T2 - 11).abs() <= 3)]
        print("floor", f, "points", len(x), "R min", x.R.min(), "in box", len(b))
        for cut in (.10, .20, 1.0):
            i = b[b.to1c <= cut]
            print("   err <=", cut, "n", len(i), "T3", (round(i["T3"].min(), 4), round(i["T3"].max(), 4)) if len(i) else None)
    print("EST_DONE")

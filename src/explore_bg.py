"""Earlier, finer search of B (Appendix S3).
Usage: python explore_bg.py jobs <jobs.txt> | est <out.csv>"""
import sys, os
import calibration
from paths import WORK
import pandas as pd

K = 1; C = "B-B"
JS = calibration.jlist(K)[:3]
GS_ = [1.75, 2.0, 2.125, 2.25]; ST = [0.25, 0.3, 0.35, 0.45]; BE = [3.0, 4.0, 6.0]; NSD = 10
EXP = f"{WORK}/calibration/fine_search"
def seeds(j): return list(calibration.sel_seeds(j))[:NSD]
def pts(): return [(j, g, st, be) for j in JS for g in GS_ for st in ST for be in BE]
def odir(j, g, st, be, sd): return f"{EXP}/{calibration.pname(j, C, g, st, be)}/s{sd}"
def ndir(j, g, sd): return f"{EXP}/{calibration.nname(j, g)}/s{sd}"

if sys.argv[1] == "jobs":
    S = calibration.S_of(K); n = 0
    with open(sys.argv[2], "w") as fh:
        for j in JS:
            for g in GS_:
                for sd in seeds(j):
                    d = ndir(j, g, sd)
                    if not os.path.exists(f"{d}/summary.json"):
                        fh.write(f"cal {d} {calibration.common(S[j])} --cell N --g {calibration.fmt(g)} --seed {sd}\n"); n += 1
        for j, g, st, be in pts():
            for sd in seeds(j):
                d = odir(j, g, st, be, sd)
                if os.path.exists(f"{d}/summary.json"): continue
                fh.write(f"cal {d} {calibration.common(S[j])} {calibration.pargs(C, g, st, be)} --seed {sd}\n"); n += 1
    print("jobs", n)
else:
    import numpy as np, math
    rows = []
    for j, g, st, be in pts():
        xs = []
        for sd in seeds(j):
            y = calibration.rb(odir(j, g, st, be, sd)); nn = calibration.read(ndir(j, g, sd))
            if y and nn: xs.append([y["T1"], y["T2"], y["T3raw"] - nn["T3"]])
        X = np.array(xs); r = {"j": j, "g": g, "st": st, "beta": be, "R": len(X)}
        if len(X) >= 2:
            for i, t in enumerate(calibration.T): r[t] = X[:, i].mean(); r["mcse_" + t] = X[:, i].std(ddof=1) / math.sqrt(len(X))
        rows.append(r)
    pd.DataFrame(rows).to_csv(sys.argv[2], index=False); print("EXPLORE_G_EST_DONE", len(rows))

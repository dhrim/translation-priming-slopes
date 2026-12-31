"""Rerun the B point and the S point with the steepest reported T3 and compare them, seed by seed, with results/quick_check_reference.csv.
Usage: python quick_check.py jobs <jobs.txt> <seeds> | compare <seeds> | reference <out.csv>"""
import sys, os
import calibration, explore_map as em
from paths import WORK, RES
import numpy as np, pandas as pd

C = f"{WORK}/check"
POINTS = [("B-B", 2, 2.125, 0.3, 4.0), ("S-B", 0, 8.0, 0.25, 1.0)]


def rerun(n):
    rows = []
    for c, j, g, st, be in POINTS:
        for sd in em.fresh(j)[:n]:
            X = em.seedrows(C, C, j, c, g, st, be, [sd])
            if len(X): rows.append({"implementation": c[0], "seed": sd, "T1": X[0, 0], "T2": X[0, 1], "T3": X[0, 2]})
            else: print("no result:", c, sd)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "jobs":
        S = {j: calibration.draw_setting(j) for j in em.JS}; L = []
        for c, j, g, st, be in POINTS:
            for sd in em.fresh(j)[:int(sys.argv[3])]:
                L += [em.line(em.d_of(C, j, c, g, st, be, sd), j, calibration.pargs(c, g, st, be), sd, S),
                      em.line(em.n_of(C, j, g, sd), j, f"--cell N --g {calibration.fmt(g)}", sd, S)]
        open(sys.argv[2], "w").write("\n".join(L) + "\n"); print("runs:", len(L))
    elif cmd == "reference":
        rerun(40).to_csv(sys.argv[2], index=False)
    else:
        d = pd.read_csv(f"{RES}/quick_check_reference.csv").merge(rerun(int(sys.argv[2])), on=["implementation", "seed"], suffixes=("_reported", "_rerun"))
        print(d[["implementation", "seed"] + [f"{t}_{s}" for t in calibration.T for s in ("reported", "rerun")]].round(5).to_string(index=False))
        print("\nmeans over", len(d) // 2, "seeds per implementation")
        print(d.drop(columns="seed").groupby("implementation").mean().round(5).T.to_string())
        for t in calibration.T: print(f"largest difference in {t}: {(d[t + '_rerun'] - d[t + '_reported']).abs().max():.2g}")

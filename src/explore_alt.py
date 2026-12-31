"""Map of B-R and B-I.
Usage: python explore_alt.py jobs <jobs.txt> | est <out.csv> <subj.csv.gz>"""
import sys, os
import calibration, explore_map as em
from paths import WORK
import numpy as np, pandas as pd

ALT = f"{WORK}/alternatives/alt"
GRID = {"B-R": ([1.0, 1.25, 1.75, 2.25, 3.0], [0.025, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4], [0.5, 1.0, 2.0, 4.0, 6.0]),
        "B-I": ([1.0, 1.25, 1.75, 2.25, 3.0], [0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.9], [0.5, 1.0, 2.0, 4.0, 6.0])}
def pts(): return [(j, c, g, st, be) for c, (G, ST, BE) in GRID.items() for j in em.JS for g in G for st in ST for be in BE]
def pargs(c, g, st, be): return f"--cell {c} --delta0 {calibration.fmt(st)} --beta {calibration.fmt(be)} --g {calibration.fmt(g)}"

def subj(a):
    d, key = a
    t = pd.read_csv(f"{d}/trials.csv")
    t["to"] = t.ct.isna()
    mc = t.groupby(["subj", "dir", "prime_type"]).ct.mean().unstack(["dir", "prime_type"])
    to = t.groupby(["subj", "dir", "prime_type"]).to.mean().unstack(["dir", "prime_type"])
    s = t.groupby("subj")[[c for c in ("z_star", "delta", "w", "gain") if c in t.columns]].first()
    s["P1c"] = mc[("L1toL2", "control")] - mc[("L1toL2", "related")]; s["P2c"] = mc[("L2toL1", "control")] - mc[("L2toL1", "related")]
    s["to1c"], s["to1r"] = to[("L1toL2", "control")], to[("L1toL2", "related")]
    s["to2c"], s["to2r"] = to[("L2toL1", "control")], to[("L2toL1", "related")]
    return s.reset_index().assign(**key)

if __name__ == "__main__":
    S = calibration.S_of(em.K)
    if sys.argv[1] == "jobs":
        L = [em.line(em.d_of(ALT, j, c, g, st, be, sd), j, pargs(c, g, st, be), sd, S)
             for j, c, g, st, be in pts() for sd in em.sel(j) if em.todo(em.d_of(ALT, j, c, g, st, be, sd))]
        open(sys.argv[2], "w").write("\n".join(L) + "\n"); print("JOBS", len(L))
    else:
        from multiprocessing import Pool
        rows, args = [], []
        for j, c, g, st, be in pts():
            r = em.summ(em.seedrows(ALT, f"{em.EX}/map", j, c, g, st, be, em.sel(j)))
            rows.append({"j": j, "cell": c, "g": g, "st": st, "beta": be, **r})
            for sd in em.sel(j):
                d = em.d_of(ALT, j, c, g, st, be, sd)
                if os.path.exists(f"{d}/trials.csv"): args.append((d, {"j": j, "cell": c, "g": g, "st": st, "beta": be, "seed": sd}))
        pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
        with Pool(16) as pool: subs = pool.map(subj, args, chunksize=20)
        pd.concat(subs).to_csv(sys.argv[3], index=False)
        print("points", len(rows), "with T", sum("T1" in r for r in rows), "ALT_DONE")

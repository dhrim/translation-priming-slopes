"""Participant-level priming in cycles for the map.
Usage: python cause_subj.py [processes]"""
import os, sys, glob, re
import numpy as np, pandas as pd
from multiprocessing import Pool
from paths import WORK, RES

EX = f"{WORK}/calibration/extra"
PAT = re.compile(r"s(\d+)_(B-B|S-B)_g([\d.]+)_([\d.]+)_b([\d.]+)$")

def one(d):
    m = PAT.search(os.path.dirname(d))
    try: t = pd.read_csv(f"{d}/trials.csv", usecols=["subj", "z_star", "delta", "w", "dir", "prime_type", "ct"])
    except Exception: return None
    j, c, g, st, be = int(m.group(1)), m.group(2), float(m.group(3)), float(m.group(4)), float(m.group(5))
    t["to"] = t.ct.isna()
    mc = t.groupby(["subj", "dir", "prime_type"]).ct.mean().unstack(["dir", "prime_type"])
    to = t.groupby(["subj", "dir", "prime_type"]).to.mean().unstack(["dir", "prime_type"])
    s = t.groupby("subj")[["z_star", "delta", "w"]].first()
    s["P1c"] = mc[("L1toL2", "control")] - mc[("L1toL2", "related")]
    s["P2c"] = mc[("L2toL1", "control")] - mc[("L2toL1", "related")]
    s["to1c"], s["to1r"] = to[("L1toL2", "control")], to[("L1toL2", "related")]
    s["to2c"], s["to2r"] = to[("L2toL1", "control")], to[("L2toL1", "related")]
    s = s.reset_index().assign(j=j, cell=c, g=g, st=st, beta=be, seed=int(os.path.basename(d)[1:]))
    return s

if __name__ == "__main__":
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    ds = sorted(d for d in glob.glob(f"{EX}/map/s*_[BS]-B_*/s*") if os.path.exists(f"{d}/trials.csv"))
    print("dirs", len(ds), flush=True)
    with Pool(P) as pool: out = [x for x in pool.map(one, ds, chunksize=20) if x is not None]
    df = pd.concat(out, ignore_index=True); df.to_csv(f"{RES}/cause_subj.csv.gz", index=False)
    print("rows", len(df), "points", df.groupby(["j", "cell", "g", "st", "beta"]).ngroups, "CAUSE_DONE")

"""New-seed measurement of B-R.
Usage: python confirm_alt.py jobs <alt_jobs.txt> <n_jobs.txt> | est <out.csv>"""
import sys, os
import calibration, explore_map as em
from paths import WORK, RES
import numpy as np, pandas as pd
CONF = f"{WORK}/alternatives/confirm"
PTS = f"{RES}/alt_points.csv"

def cands():
    d = pd.read_csv(PTS); d = d[(d.cell == "B-R") & (abs(d.T1 - 44) <= 3) & (abs(d.T2 - 11) <= 3) & (d.to1c <= 0.20)]
    return [(int(r.j), "B-R", float(r.g), float(r.st), float(r.beta), float(r.T3), float(r.to1c)) for _, r in d.iterrows()]
def pargs(c, g, st, be): return f"--cell {c} --delta0 {calibration.fmt(st)} --beta {calibration.fmt(be)} --g {calibration.fmt(g)}"
def to1c(d):
    try: t = pd.read_csv(f"{d}/trials.csv", usecols=["dir", "prime_type", "ct"])
    except Exception: return np.nan
    x = t[(t.dir == "L1toL2") & (t.prime_type == "control")]; return x.ct.isna().mean()

if __name__ == "__main__":
    S = calibration.S_of(em.K); C = cands()
    if sys.argv[1] == "jobs":
        A, N = [], []
        for j, c, g, st, be, _, _ in C:
            for sd in em.fresh(j):
                d = em.d_of(CONF, j, c, g, st, be, sd)
                if em.todo(d): A.append(em.line(d, j, pargs(c, g, st, be), sd, S))
                n = em.n_of(em.CONF, j, g, sd)
                if em.todo(n): N.append(em.line(n, j, f"--cell N --g {calibration.fmt(g)}", sd, S))
        N = list(dict.fromkeys(N))
        open(sys.argv[2], "w").write("\n".join(A) + "\n"); open(sys.argv[3], "w").write("\n".join(N) + "\n")
        print("CANDS", len(C), "ALT_JOBS", len(A), "N_JOBS", len(N))
    else:
        rows = []
        for j, c, g, st, be, s3, sto in C:
            r = em.summ(em.seedrows(CONF, em.CONF, j, c, g, st, be, em.fresh(j)))
            tos = [to1c(em.d_of(CONF, j, c, g, st, be, sd)) for sd in em.fresh(j)]
            rows.append({"j": j, "g": g, "st": st, "beta": be, "sel_T3": s3, "sel_to1c": sto, **r, "to1c": np.nanmean(tos),
                         "in_T1T2": bool(r.get("T1") is not None and abs(r["T1"] - 44) <= 3 and abs(r["T2"] - 11) <= 3)})
        out = pd.DataFrame(rows).sort_values("T3"); out.to_csv(sys.argv[2], index=False); print(out.round(4).to_string())
        for cut in (0.10, 0.20):
            ok = out[out.in_T1T2 & (out.to1c <= cut)]; print(f"in box, error rate <= {cut}:", len(ok), "min T3:", ok.T3.min() if len(ok) else None)
        print("CONFIRM_DONE")

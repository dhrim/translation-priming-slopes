"""New-seed measurement of the B boundary candidates.
Usage: python explore_border.py jobs <jobs.txt> | est <border.csv>"""
import sys, os
import calibration, explore_map as em
from paths import RES
import numpy as np, pandas as pd

def cands():
    mp = pd.read_csv(f"{RES}/map.csv"); mp = mp[mp.cell == "B-B"]
    g2 = pd.read_csv(f"{os.path.dirname(em.EX)}/fine_search/est.csv").assign(cell="B-B")
    d = pd.concat([mp, g2], ignore_index=True).dropna(subset=["T1", "T2", "T3"])
    k = (abs(d.T1 - 44) <= 3 + 2 * d.mcse_T1) & (abs(d.T2 - 11) <= 3 + 2 * d.mcse_T2) & (d.T3 <= -0.016 + 3 * d.mcse_T3)
    d = d[k].drop_duplicates(["j", "g", "st", "beta"])
    return [(int(r.j), "B-B", float(r.g), float(r.st), float(r.beta), float(r.T3)) for _, r in d.iterrows()]

if __name__ == "__main__":
    S = calibration.S_of(em.K); C = cands()
    if sys.argv[1] == "jobs":
        L = []
        for j, c, g, st, be, _ in C:
            for sd in em.fresh(j):
                for d, a in ((em.d_of(em.CONF, j, c, g, st, be, sd), calibration.pargs(c, g, st, be)), (em.n_of(em.CONF, j, g, sd), f"--cell N --g {calibration.fmt(g)}")):
                    if em.todo(d): L.append(em.line(d, j, a, sd, S))
        L = list(dict.fromkeys(L)); open(sys.argv[2], "w").write("\n".join(L) + "\n"); print("CANDS", len(C), "JOBS", len(L))
    else:
        rows = []
        for j, c, g, st, be, s3 in C:
            r = em.summ(em.seedrows(em.CONF, em.CONF, j, c, g, st, be, em.fresh(j)))
            rows.append({"j": j, "g": g, "st": st, "beta": be, "sel_T3": s3, **r,
                         "in_T1T2": bool(r.get("T1") is not None and abs(r["T1"] - 44) <= 3 and abs(r["T2"] - 11) <= 3)})
        out = pd.DataFrame(rows).sort_values("T3"); out.to_csv(sys.argv[2], index=False)
        ok = out[out.in_T1T2]; print(out.round(4).to_string()); print("in box:", len(ok), "min T3:", ok.T3.min() if len(ok) else None); print("BORDER_DONE")

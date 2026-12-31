"""All points evaluated during calibration.
Usage: python ana_t3.py <out.csv> [repetition...]"""
import sys, os, json
import calibration
import pandas as pd

out = sys.argv[1]
ks = [int(x) for x in sys.argv[2:]] or [k for k in range(1, 21) if os.path.exists(f"{calibration.RD(k)}/cal/points.txt")]
rows = []
for k in ks:
    Lk = calibration.locked(k); picked = {v["name"] for v in Lk["locked"].values()} if Lk else set()
    rep = json.load(open(f"{calibration.RD(k)}/report.json")) if os.path.exists(f"{calibration.RD(k)}/report.json") else None
    for p in calibration.points(k):
        if p["cell"] not in ("B-B", "S-B"): continue
        o = calibration.est(k, p["name"], p["j"], p["g"], calibration.sel_seeds(p["j"]))
        if not o: continue
        r = {"k": k, "j": p["j"], "cell": p["cell"], "st": p["st"], "beta": p["beta"], **o, "picked": p["name"] in picked}
        if rep:
            u = rep["units"].get(f"{p['j']}|{p['cell']}|{calibration.fmt(p['g'])}", {})
            if u.get("name") == p["name"] and u.get("judge"):
                for t in calibration.T: r["judge_" + t] = u["judge"][t]
                r["judge_success"] = u["success"]
        rows.append(r)
    print(f"rep{k:02d} points {sum(1 for r in rows if r['k'] == k)}", flush=True)
pd.DataFrame(rows).to_csv(out, index=False); print("ANA_T3_DONE", len(rows))

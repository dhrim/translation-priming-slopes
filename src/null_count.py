"""Type I error of R2 in cells with a true slope of zero.
Usage: python null_count.py <out.json>"""
import sys, glob, json
import numpy as np
from paths import WORK
fs = glob.glob(f"{WORK}/calibration/runs/rep*/cal/s*_N_g*/s*/summary.json")
res = {}
for f in fs:
    g = f.split("_N_g")[1].split("/")[0]
    try: s = json.load(open(f))["slope"]
    except Exception: continue
    if "p_L2toL1" not in s: continue
    res.setdefault(g, []).append((s["slope_L2toL1"], s["p_L2toL1"], s.get("model")))
out = {}
for g, v in sorted(res.items()):
    a = np.array([x[:2] for x in v])
    out[g] = {"runs": len(v), "R2_rate": float(np.mean((a[:, 0] < 0) & (a[:, 1] < .05))), "pos_rate": float(np.mean((a[:, 0] > 0) & (a[:, 1] < .05))),
              "mean_slope": float(a[:, 0].mean()), "sd_slope": float(a[:, 0].std(ddof=1)), "intercepts_model": float(np.mean([x[2] == "intercepts" for x in v]))}
json.dump(out, open(sys.argv[1], "w"), indent=1); print(json.dumps(out, indent=1)); print("NULL_COUNT_DONE")

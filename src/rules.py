"""Calibrated values and rates of the simplified rules R1, R2 and R2' (Tables 1 and 2, Appendix S2).
Usage: python rules.py <repetition...>"""
import sys, os, json
import numpy as np
from scipy import stats
import calibration as cal
from paths import RES

A = .05
RULES = {"R1": lambda f: f["D1_L1toL2"] > 0 and f["D1p_L1toL2"] < A and f["D1_L2toL1"] > 0 and f["D1p_L2toL1"] < A,
         "R2": lambda f: f["lin"]["p2:z"] < 0 and f["lin"]["p_p2:z"] < A,
         "R2p": lambda f: f["lin"]["p2:z"] < 0 and f["lin"]["p_p2:z"] < A and f["lin"]["p1:z"] > 0 and f["lin"]["p_p1:z"] < A}


def t_interval(x):
    m, h = np.mean(x), stats.t.ppf(.975, len(x) - 1) * np.std(x, ddof=1) / np.sqrt(len(x))
    return {"mean": float(m), "lo": float(m - h), "hi": float(m + h)}


def studies(k, cell):
    fs = [json.load(open(f"{d}/feat.json")) for d in cal.study_dirs(k, cell) if os.path.exists(f"{d}/feat.json")]
    return [f for f in fs if f["fit_ok"]]


if __name__ == "__main__":
    ks = [int(x) for x in sys.argv[1:]]; R = {k: json.load(open(f"{cal.RD(k)}/report.json")) for k in ks}
    ok = [k for k in ks if R[k]["eval_success"]]; n, s = len(ks), len(ok); out = {"calibration": {}, "rules": {}}
    for c in ("B-B", "S-B"):
        u = [v for r in R.values() for key, v in r["units"].items() if key.split("|")[1] == c]
        out["calibration"][c[0]] = {"settings": len(u), "success": sum(v["success"] for v in u),
                                    **{t: [float(q) for q in np.quantile([v["judge"][t] for v in u if v.get("judge")], (0, .5, 1))] for t in cal.T}}
    out["evaluation_settings"] = {"settings": n, "success": s, "ci95": [float(stats.beta.ppf(.025, s, n - s + 1)) if s else 0., float(stats.beta.ppf(.975, s + 1, n - s)) if s < n else 1.]}
    F = {(k, c): studies(k, c) for k in ok for c in ("B-B", "S-B")}
    out["studies"] = {c[0]: sum(len(F[k, c]) for k in ok) for c in ("B-B", "S-B")}
    for nm, rule in RULES.items():
        b, sr = (np.array([np.mean([bool(rule(f)) for f in F[k, c]]) for k in ok]) for c in ("B-B", "S-B"))
        out["rules"][nm] = {"rate_B": float(b.mean()), "rate_S": float(sr.mean()), "difference": t_interval(b - sr)}
    json.dump(out, open(f"{RES}/rules.json", "w"), indent=1); print(json.dumps(out, indent=1))

"""Calibration of B and S (20 repetitions of 9 settings) and simulated studies at the evaluation setting.
Usage: python calibration.py init <repetition...> | step <jobs.txt> <repetition...>"""
import sys, os, json, math, random
from math import erf, sqrt
import numpy as np, pandas as pd
from paths import WORK

RUNS = f"{WORK}/calibration/runs"
TARGET = {"T1": 44.0, "T2": 11.0, "T3": -0.0190}; EPS = {"T1": 3.0, "T2": 3.0, "T3": 0.0127}; T = ["T1", "T2", "T3"]
GB, GS = 1.75, 5.0
NOISE = {"2023": "", "2021": "--var_subj 0.0127 --var_item 0.0038 --var_res 0.0621"}
BLADDER = [0.125, 0.25, 0.5, 1.0, 2.0, 4.0]
LADDER = {"B-B": [0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25], "S-B": [0.125, 0.25, 0.375, 0.5, 0.625, 0.75]}
CENTER = {"B-B": (0.15, 0.5), "S-B": (0.5, 0.25)}
SARG = {"B-B": "--delta0", "S-B": "--w0"}
NSET, EVAL = 9, 8


def fmt(x): return str(int(x)) if float(x).is_integer() else f"{x:g}"
def SB(j): return 5_000_000 + 1000 * j
def sel_seeds(j): return range(SB(j) + 1, SB(j) + 11)
def judge_seeds(j): return range(SB(j) + 61, SB(j) + 81)
def main_seeds(j): return range(SB(j) + 101, SB(j) + 121)
def RD(k): return f"{RUNS}/rep{k:02d}"
def jlist(k): return [NSET * (k - 1) + i for i in range(NSET)]
def eval_setting(k): return jlist(k)[EVAL]


def draw_setting(j):
    r = random.Random(20261209000 + j)
    return {"j": j, "mapping": r.choice(["linear", "exp", "sigmoid"]), "k": r.choice([4, 8, 16]),
            "rel": round(r.uniform(0.68, 0.81), 3), "noise": r.choice(["2023", "2021"])}
def S_of(k): return {j: draw_setting(j) for j in jlist(k)}
def common(s, n=30, m0=16):
    return f"--n {n} --m0 {m0} --k {s['k']} --rel {s['rel']:.3f} --mapping {s['mapping']} --b 16.7 {NOISE[s['noise']]}".strip()
def pargs(cell, g, st, be): return f"--cell {cell} {SARG[cell]} {fmt(st)} --beta {fmt(be)} --g {fmt(g)}"
def pname(j, cell, g, st, be): return f"s{j:03d}_{cell}_g{fmt(g)}_{fmt(st)}_b{fmt(be)}"
def nname(j, g): return f"s{j:03d}_N_g{fmt(g)}"


def points(k):
    f = f"{RD(k)}/cal/points.txt"; out = []
    if not os.path.exists(f): return out
    for l in open(f):
        nm, j, c, g, st, be = l.split(); out.append({"name": nm, "j": int(j), "cell": c, "g": float(g), "st": float(st), "beta": float(be)})
    return out
def add_points(k, pts):
    have = {p["name"] for p in points(k)}; n = 0
    with open(f"{RD(k)}/cal/points.txt", "a") as fh:
        for j, c, g, st, be in pts:
            nm = pname(j, c, g, st, be)
            if nm not in have: fh.write(f"{nm} {j} {c} {fmt(g)} {fmt(st)} {fmt(be)}\n"); have.add(nm); n += 1
    return n


def init(k):
    if os.path.exists(f"{RD(k)}/cal/points.txt"): return
    os.makedirs(f"{RD(k)}/cal", exist_ok=True); pts = []
    for j in jlist(k):
        for c, g in (("B-B", GB), ("S-B", GS)):
            i, bi = LADDER[c].index(CENTER[c][0]), BLADDER.index(CENTER[c][1])
            pts += [(j, c, g, LADDER[c][a], BLADDER[b]) for a in (i - 1, i, i + 1) for b in (bi - 1, bi, bi + 1)
                    if 0 <= a < len(LADDER[c]) and 0 <= b < len(BLADDER)]
    print(f"rep{k:02d}: points {add_points(k, pts)}")


def Phi(x): return 0.5 * (1 + np.vectorize(erf)(np.asarray(x) / sqrt(2)))
def read(d):
    """Observed priming effects and the fitted L2-L1 slope of one run."""
    try: r = json.load(open(f"{d}/summary.json"))
    except Exception: return None
    dd = {x["dir"]: x["mean_ms"] for x in r.get("d_by_direction", [])}; sl = r.get("slope", {})
    if "error" in sl or "slope_L2toL1" not in sl or dd.get("L1toL2") is None or dd.get("L2toL1") is None: return None
    return {"T1": float(dd["L1toL2"]), "T2": float(dd["L2toL1"]), "T3": float(sl["slope_L2toL1"])}
_cache = {}
def rb(d):
    """T1 and T2 as conditional expectations of the truncated lognormal RT, and the fitted slope."""
    if d in _cache: return _cache[d]
    if not os.path.exists(f"{d}/summary.json"): return None
    m = json.load(open(f"{d}/meta.json")); t = pd.read_csv(f"{d}/trials.csv", usecols=["subj", "dir", "prime_type", "ct"])
    t = t[t.ct.notna()]; s = math.sqrt(m["sigma2"]); mu = np.log(m["a0"] + m["b"] * t.ct.values)
    lo, hi = math.log(m["rt_min"]), math.log(m["rt_max"])
    part = np.exp(mu + s * s / 2) * (Phi((hi - mu - s * s) / s) - Phi((lo - mu - s * s) / s)); pk = Phi((hi - mu) / s) - Phi((lo - mu) / s)
    t = t.assign(e=part / pk)
    g = t.groupby(["subj", "dir", "prime_type"]).e.mean().unstack("prime_type")
    pr = (g["control"] - g["related"]).groupby(level="dir").mean()
    y = read(d); out = None
    if y: out = {"T1": float(pr["L1toL2"]), "T2": float(pr["L2toL1"]), "T3raw": y["T3"]}
    _cache[d] = out; return out


def est(k, name, j, g, seeds):
    xs = []
    for sd in seeds:
        y = rb(f"{RD(k)}/cal/{name}/s{sd}"); n = read(f"{RD(k)}/cal/{nname(j, g)}/s{sd}")
        if y and n: xs.append([y["T1"], y["T2"], y["T3raw"] - n["T3"]])
    X = np.array(xs); R = len(X)
    if R < len(seeds): return None
    o = {"R": R}
    for i, t in enumerate(T): o[t] = float(X[:, i].mean()); o["mcse_" + t] = float(X[:, i].std(ddof=1) / math.sqrt(R))
    o["D"] = sum(abs(o[t] - TARGET[t]) / EPS[t] for t in T)
    o["in_eps"] = all(abs(o[t] - TARGET[t]) <= EPS[t] for t in T)
    o["border"] = any(abs(abs(o[t] - TARGET[t]) - EPS[t]) <= 2 * o["mcse_" + t] for t in T)
    return o
def pick(vs):
    ins = [x for x in vs if x[1]["in_eps"]]
    return min(ins or vs, key=lambda x: x[1]["D"])
def groups(k):
    g, inc = {}, set()
    for p in points(k):
        o = est(k, p["name"], p["j"], p["g"], sel_seeds(p["j"])); key = (p["j"], p["cell"], p["g"])
        if o: g.setdefault(key, []).append((p, o))
        else: inc.add(key)
    return {kk: v for kk, v in g.items() if kk not in inc}, inc


def finished(d, typ): return os.path.exists(f"{d}/{'summary.json' if typ == 'cal' else 'feat.json'}") or os.path.exists(f"{d}/FAILED")
def point_jobs(k, pts, seeds):
    S = S_of(k); out = {}
    for p in pts:
        for sd in seeds(p["j"]):
            for nm, a in ((p["name"], pargs(p["cell"], p["g"], p["st"], p["beta"])), (nname(p["j"], p["g"]), f"--cell N --g {fmt(p['g'])}")):
                d = f"{RD(k)}/cal/{nm}/s{sd}"
                if not finished(d, "cal"): out[d] = f"cal {d} {common(S[p['j']])} {a} --seed {sd}"
    return list(out.values())


def extend(k):
    """Extend the grid where the best point lies at the end of the range tried so far."""
    sf = f"{RD(k)}/cal/stopped.json"; stopped = json.load(open(sf)) if os.path.exists(sf) else {}; new = []
    for (j, c, gg), vs in groups(k)[0].items():
        key = f"{j}|{c}|{fmt(gg)}"
        if key in stopped: continue
        best = pick(vs)[0]; ts = sorted({p["st"] for p, _ in vs}); tb = sorted({p["beta"] for p, _ in vs}); add = []
        for val, tried, L, mk in ((best["st"], ts, LADDER[c], lambda v: [(j, c, gg, v, b) for b in tb]),
                                  (best["beta"], tb, BLADDER, lambda v: [(j, c, gg, s, v) for s in ts])):
            if val not in (tried[0], tried[-1]): continue
            i = L.index(val); kk = i - 1 if val == tried[0] else i + 1
            if 0 <= kk < len(L): add += mk(L[kk])
        if not add: stopped[key] = "interior_or_end"; continue
        new += add
    n = add_points(k, new); json.dump(stopped, open(sf, "w"), indent=1); return n


def lock(k):
    g, inc = groups(k); L = {}
    for key in sorted(g): p, o = pick(g[key]); L[f"{key[0]}|{key[1]}|{fmt(key[2])}"] = {**p, "sel": o}
    json.dump({"locked": L, "failed": [f"{a}|{b}|{fmt(c)}" for a, b, c in sorted(inc)]}, open(f"{RD(k)}/cal/locked.json", "w"), indent=1)
def locked(k):
    f = f"{RD(k)}/cal/locked.json"
    return json.load(open(f)) if os.path.exists(f) else None


def report(k):
    """Rerun values of the chosen points and calibration success."""
    Lk = locked(k); units = {key: {"success": False} for key in Lk["failed"]}
    for key, p in Lk["locked"].items():
        o = est(k, p["name"], p["j"], p["g"], judge_seeds(p["j"]))
        units[key] = {"name": p["name"], "st": p["st"], "beta": p["beta"], "judge": o, "success": bool(o and o["in_eps"])}
    ev = [units.get(f"{eval_setting(k)}|{c}|{fmt(g)}", {}).get("success", False) for c, g in (("B-B", GB), ("S-B", GS))]
    json.dump({"units": units, "eval_success": all(ev)}, open(f"{RD(k)}/report.json", "w"), indent=1)


def study_dirs(k, cell): return [f"{RD(k)}/sim/base/s{eval_setting(k):03d}_{cell[0]}/s{sd}" for sd in main_seeds(eval_setting(k))]
def study_jobs(k):
    if not json.load(open(f"{RD(k)}/report.json"))["eval_success"]: return []
    j = eval_setting(k); L = locked(k)["locked"]; out = []
    for c, g in (("B-B", GB), ("S-B", GS)):
        p = L[f"{j}|{c}|{fmt(g)}"]
        for d in study_dirs(k, c):
            if not finished(d, "sim"): out.append(f"sim {d} {common(S_of(k)[j])} {pargs(c, g, p['st'], p['beta'])} --seed {d.split('/s')[-1]}")
    return out


def stage_jobs(k):
    init(k)
    if not locked(k):
        while True:
            jobs = point_jobs(k, points(k), sel_seeds)
            if jobs: return "selection", jobs
            if not extend(k): break
        lock(k)
    if not os.path.exists(f"{RD(k)}/report.json"):
        jobs = point_jobs(k, locked(k)["locked"].values(), judge_seeds)
        if jobs: return "evaluation", jobs
        report(k)
    jobs = study_jobs(k)
    return ("studies", jobs) if jobs else ("done", [])


if __name__ == "__main__":
    if sys.argv[1] == "init": [init(int(x)) for x in sys.argv[2:]]
    else:
        lines = []
        for k in map(int, sys.argv[3:]):
            st, jobs = stage_jobs(k); print(f"rep{k:02d} {st} {len(jobs)}"); lines += jobs
        open(sys.argv[2], "w").write("\n".join(lines) + ("\n" if lines else "")); print("jobs", len(lines))

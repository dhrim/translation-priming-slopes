"""Simulate one masked priming study with lexical decision; writes trials.csv and meta.json."""
from __future__ import annotations
import argparse, json, math, os, time, csv
from collections import Counter
import numpy as np
from multilink_np import Params, parse_input_line, levenshtein
from testbed import Testbed, Mech, mech_from_z, CELLS, L1, L2

ap = argparse.ArgumentParser()
ap.add_argument("--ex", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--cell", default="N", choices=CELLS)
ap.add_argument("--n", type=int, default=30); ap.add_argument("--m0", type=int, default=16)
ap.add_argument("--k", type=int, default=8); ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--delta0", type=float, default=0.15); ap.add_argument("--w0", type=float, default=0.5)
ap.add_argument("--beta", type=float, default=2.0); ap.add_argument("--mapping", default="sigmoid", choices=["linear", "exp", "sigmoid"])
ap.add_argument("--floor", type=float, default=-0.4)
ap.add_argument("--rel", type=float, default=0.75)
ap.add_argument("--g", type=float, required=True); ap.add_argument("--b", type=float, default=16.7)
ap.add_argument("--polysemy", default="dup", choices=["dup", "reuse"])
ap.add_argument("--cycles", type=int, default=40)
ap.add_argument("--rt_mean_target", type=float, default=703.0)
ap.add_argument("--var_subj", type=float, default=0.0136); ap.add_argument("--var_item", type=float, default=0.0076); ap.add_argument("--var_res", type=float, default=0.0647)
ap.add_argument("--rt_min", type=float, default=200); ap.add_argument("--rt_max", type=float, default=2000)
args = ap.parse_args()
b = args.b; prime_cycles = int(round(50.0 / b)); DIRS = ("L1toL2", "L2toL1")
t_start = time.time()
rng = np.random.default_rng(args.seed)
os.makedirs(args.out, exist_ok=True)
p = Params.from_json(f"{args.ex}/parameters.json")
p.conn["OS_alpha"] = p.conn["SO_alpha"] = 0.03 * args.g
lex = f"{args.ex}/Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv"

# Items: non-cognate pairs with a one-to-one translation
ref = Testbed(p, k=1, polysemy=args.polysemy); ref.build_from_lexicon(lex)
freq = {}
for r in csv.DictReader(open(lex, encoding="utf-8-sig")):
    if r["Exclude"].startswith("//"): continue
    freq[("L1", r["Dutch:O"].strip())] = float(r["Dutch:O:Freq"] or 0); freq[("L2", r["English:O"].strip())] = float(r["English:O:Freq"] or 0)
allp = ref.pairs(); c1 = Counter(q["l1"] for q in allp); c2 = Counter(q["l2"] for q in allp)
cands = [q for q in allp if q["score"] <= 0.2 and 3 <= len(q["l1"]) <= 8 and 3 <= len(q["l2"]) <= 8
         and freq[("L1", q["l1"])] >= 1.0 and freq[("L2", q["l2"])] >= 1.0 and c1[q["l1"]] == 1 and c2[q["l2"]] == 1]
idx = rng.permutation(len(cands)); ni = 2 * args.m0
items = {"L1toL2": [cands[i] for i in idx[:ni]], "L2toL1": [cands[i] for i in idx[ni:2 * ni]]}
rest = [cands[i] for i in idx[2 * ni:]]
if len(rest) < 20: raise SystemExit(f"too few candidate items: {len(rest)} left")
ctrl_pool = {"L1toL2": rest[: len(rest) // 2], "L2toL1": rest[len(rest) // 2:]}

# Control primes: same length band, closest log frequency, dissimilar to the target
PL = {"L1toL2": ("l1", "l2", "L1"), "L2toL1": ("l2", "l1", "L2")}
def band(L): return 0 if L <= 4 else (1 if L <= 6 else 2)
def oscore(a, c): ml = max(len(a), len(c)); return (ml - levenshtein(a, c)) / ml
def assign(dr):
    pk, tk, fk = PL[dr]; out, used = [], set()
    for q in items[dr]:
        rp, tgt = q[pk], q[tk]; lf = math.log(freq[(fk, rp)]); best = None
        for c in ctrl_pool[dr]:
            w = c[pk]
            if id(c) in used or oscore(w, tgt) > 0.2: continue
            key = (0 if band(len(w)) == band(len(rp)) else abs(len(w) - len(rp)), abs(math.log(freq[(fk, w)]) - lf), w)
            if best is None or key < best[0]: best = (key, c)
        if best is None: raise SystemExit(f"no matched control prime: {dr} {tgt}")
        used.add(id(best[1])); out.append(best[1][pk])
    return out
ctrl = {dr: assign(dr) for dr in DIRS}


def trials_for(s: int) -> list[dict]:
    """Trials of participant s; the related/control assignment alternates over two lists."""
    T = []
    for dr in DIRS:
        pk, tk, _ = PL[dr]
        for j, q in enumerate(items[dr]):
            rel = ((j % 2) == 0) ^ (s % 2 == 1)
            T.append({"dir": dr, "prime_type": "related" if rel else "control", "prime": q[pk] if rel else ctrl[dr][j],
                      "target": q[tk], "item": f"{dr}:{q[tk]}", "pool": f"{L2}:O" if dr == "L1toL2" else f"{L1}:O"})
    return T


def respond(tb, tr):
    h = tb.run(parse_input_line(f"0:{tr['prime']},{prime_cycles}:{tr['target']}", args.cycles), args.cycles)
    return tb.threshold_response(h, [tr["pool"]])


# RT mapping: a0 sets the mean control RT of a network without a deficit
sigma2 = args.var_subj + args.var_item + args.var_res
tbN = Testbed(p, k=args.k, mech=Mech(), polysemy=args.polysemy); tbN.build_from_lexicon(lex)
cN = [respond(tbN, tr) for lst in (0, 1) for tr in trials_for(lst) if tr["prime_type"] == "control"]
ct_bar = float(np.mean([c for o, c in cN if o == "YES"]))
a0 = args.rt_mean_target * math.exp(-sigma2 / 2) - b * ct_bar
if not a0 > 0: raise SystemExit(f"a0 <= 0: {a0}")

sd_s, sd_i, sd_r = math.sqrt(args.var_subj), math.sqrt(args.var_item), math.sqrt(args.var_res)
item_eff, rows = {}, []
for s in range(args.n):
    z = float(rng.standard_normal()); z_obs = z + float(rng.standard_normal()) * math.sqrt((1 - args.rel) / args.rel)
    mech = mech_from_z(args.cell, z, args.delta0, args.w0, args.beta, args.mapping, args.floor)
    tb = Testbed(p, k=args.k, mech=mech, polysemy=args.polysemy); tb.build_from_lexicon(lex)
    u_s = float(rng.standard_normal()) * sd_s
    T = trials_for(s)
    for ti in rng.permutation(len(T)):
        tr = T[ti]
        if tr["item"] not in item_eff: item_eff[tr["item"]] = float(rng.standard_normal()) * sd_i
        e = float(rng.standard_normal()) * sd_r
        o, ct = respond(tb, tr)
        if o == "YES":
            rt = math.exp(math.log(b * ct + a0) + u_s + item_eff[tr["item"]] + e)
            status = "ok" if args.rt_min <= rt <= args.rt_max else "rt_out"
        else:
            ct, rt, status = float("nan"), float("nan"), "error"
        rows.append({"subj": s, "z_star": z, "z_obs": z_obs, **mech.as_dict(),
                     **{c: tr[c] for c in ("dir", "prime_type", "target", "prime", "item")}, "ct": ct, "rt_ms": rt, "status": status})

with open(f"{args.out}/trials.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
meta = {**vars(args), "a0": a0, "ct_bar_N": ct_bar, "sigma2": sigma2, "n_trials": len(rows), "errors": sum(r["status"] == "error" for r in rows),
        "rt_out": sum(r["status"] == "rt_out" for r in rows), "sec_total": time.time() - t_start}
json.dump(meta, open(f"{args.out}/meta.json", "w"), indent=1)

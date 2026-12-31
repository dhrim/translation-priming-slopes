#!/usr/bin/env bash
# Dijkstra et al. (2023) items run in the Java release (Appendix S1).
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
ML=$REPO/multilink; EX=$ML/release/simulations/example; JAR=$ML/release/multilink-v2.2.0.jar
DATA=$REPO/data/dijkstra2023; OUT=$REPO/work/out; R=$REPO/work/repro2023; mkdir -p "$OUT"
mkdir -p "$R"; cd "$R"

python - "$DATA" "$EX" <<'PY'
import csv, sys, statistics, collections, json
data, ex = sys.argv[1], sys.argv[2]
lex = csv.DictReader(open(f"{ex}/Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv", encoding="utf-8-sig"))
nl, en = set(), set()
for row in lex:
    if row["Exclude"].strip(): continue
    nl.add(row["Dutch:O"].strip().upper()); en.add(row["English:O"].strip().upper())
pairs = {}
rts = {1: collections.defaultdict(list), 2: collections.defaultdict(list)}
for expno, fn in ((1, "Dataset_CogNei_Exp1_40pp.txt"), (2, "Dataset_CogNei_Exp2_40pp.txt")):
    rows = list(csv.DictReader(open(f"{data}/{fn}", encoding="utf-8", errors="replace"), delimiter="\t"))
    def norm(k): k = (k or "").strip(); return {"Response": "Response?", "Errors": "Error", "Acc": "Error"}.get(k, k)
    rows = [{norm(k): v for k, v in r.items()} for r in rows]
    if expno == 2: print("Exp2 columns:", list(rows[0].keys()))
    by_subj = collections.defaultdict(list)
    for r in rows:
        if r["Cond"] == "nw" or r["Error"] != "0" or r["Response?"] != "1": continue
        by_subj[r["Subject"]].append(r)
    for s, rs in by_subj.items():
        x = [float(r["RT"]) for r in rs]; m = statistics.mean(x); sd = statistics.pstdev(x) or 1.0
        for r in rs:
            z = (float(r["RT"]) - m) / sd
            if -2.5 <= z <= 2.5:
                key = (r["PrimeWord"].strip().upper(), r["TargetWord"].strip().upper())
                pairs[key] = r["Cond"]; rts[expno][key].append(float(r["RT"]))
items = []
for (p, t), c in sorted(pairs.items(), key=lambda kv: (kv[1], kv[0])):
    cov = (p in nl) and (t in en)
    items.append({"prime": p, "target": t, "cond": c, "covered": cov, "prime_in_lex": p in nl, "target_in_lex": t in en,
                  "rt1": statistics.mean(rts[1][(p, t)]) if rts[1][(p, t)] else None,
                  "rt2": statistics.mean(rts[2][(p, t)]) if rts[2][(p, t)] else None})
json.dump(items, open("items.json", "w"), indent=1)
print("pairs:", len(items), " covered by public lexicon:", sum(i["covered"] for i in items))
print("by cond:", collections.Counter(i["cond"] for i in items))
print("covered by cond:", collections.Counter(i["cond"] for i in items if i["covered"]))
with open("input_all.txt", "w") as f:
    for i in items: f.write(f"0:{i['prime']},2:{i['target']}\n")
with open("input_targets_only.txt", "w") as f:
    for i in items: f.write(f"0:{i['target']}\n")
PY

mk() {
  local name=$1
  local sedx=$2
  local d="$R/$name"
  rm -rf "$d"; mkdir -p "$d"
  cp "$EX"/Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv "$EX"/associations.txt "$d"/
  sed -e "$sedx" "$EX"/parameters.json > "$d"/parameters.json
  cp input_all.txt "$d"/input.txt
  cat > "$d"/settings.json <<EOF
{ "parametersFile": "parameters.json", "lexiconFile": "Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv",
  "associationsFile": "associations.txt", "associationsRefLang": "English:O", "commentToken": "//", "dataSeparatorToken": ",",
  "taskInputArgs": "English:O", "taskOutputArgs": "English:O", "inputFile": "input.txt", "outputFile": "output.csv", "matrixFiles": "",
  "numberOfCycles": 40, "task": "LeD", "criterion": "Threshold",
  "charts": { "displayCharts": false, "orthography": false, "phonology": false, "semantics": false, "language": false, "numItems": 0 } }
EOF
  ( cd "$d" && java -Djava.awt.headless=true -cp "$JAR" nl.ru.donders.multilink.run.ModelTUI settings.json > run.log 2>&1 ) || true
  echo "=== $name: $(grep -c . "$d"/output.csv) output lines; params: $(grep -E 'OO_gamma|PP_gamma|SS_gamma|SS_multiplier' "$d"/parameters.json | tr -d ' \n')"
}
mk a_example   's/^$//'
mk b_LI_std    's/"OO_gamma": 0.0/"OO_gamma": -0.0001/; s/"PP_gamma": 0.0/"PP_gamma": -0.0001/; s/"SS_gamma": -0.05/"SS_gamma": -0.0001/; s/"SS_multiplier": 0.0/"SS_multiplier": 1.0/'
mk c_noLI      's/"SS_gamma": -0.05/"SS_gamma": 0.0/; s/"SS_multiplier": 0.0/"SS_multiplier": 1.0/'
python - "$R" "$OUT" <<'PY'
import json, sys, statistics, math
R, OUT = sys.argv[1], sys.argv[2]; items = json.load(open(f"{R}/items.json"))
def pearson(x, y):
    mx, my = statistics.mean(x), statistics.mean(y)
    sxy = sum((a-mx)*(b-my) for a, b in zip(x, y)); sx = math.sqrt(sum((a-mx)**2 for a in x)); sy = math.sqrt(sum((b-my)**2 for b in y))
    return sxy/(sx*sy) if sx and sy else float('nan')
def read_out(path):
    ct = {}
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if not line or line.startswith("Stimulus,"): continue
        parts = line.split(","); out, pool, cyc = parts[-3], parts[-2], parts[-1]; stim = ",".join(parts[:-3])
        ct[stim] = (out, float(cyc) if cyc else float('nan'))
    return ct
human = {1: {"cog": 577, "nei": 628, "tra": 608, "con": 625}, 2: {"cog": 595, "nei": 654, "tra": 618, "con": 645}}
print("human condition means (paper Table 3 / Table 5):", human)
summary = {}
for name in ["a_example", "b_LI_std", "c_noLI"]:
    ct = read_out(f"{R}/{name}/output.csv"); rec = []
    for i in items:
        out, c = ct.get(f"0:{i['prime']},2:{i['target']}", ("?", float('nan'))); rec.append({**i, "resp": out, "ct": c})
    yes = [r for r in rec if r["resp"] == "YES"]
    print(f"\n=== {name}: YES {len(yes)}/{len(rec)}; strict(prime&target in lexicon)&YES {sum(1 for r in yes if r['covered'])}; NO among strict: {sum(1 for r in rec if r['covered'] and r['resp']!='YES')}; NO among target-in-lexicon: {sum(1 for r in rec if r['target_in_lex'] and r['resp']!='YES')}")
    summary[name] = {}
    for scope, flag in (("strict", "covered"), ("lenient_target_in_lex", "target_in_lex")):
        print(f"  -- {scope} --"); summary[name][scope] = {}
        for expno in (1, 2):
            sub = [r for r in yes if r[flag] and r[f"rt{expno}"] is not None]
            if len(sub) > 2:
                r_all = pearson([r['ct'] for r in sub], [r[f'rt{expno}'] for r in sub])
                print(f"  Exp{expno}: N={len(sub)} r(CT, RT)={r_all:.3f}  (paper overall: r=.68 N=100 / r=.67 N=101)")
                conds = {}
                for cond in ["cog", "nei", "tra", "con"]:
                    s2 = [r for r in sub if r["cond"] == cond]
                    if len(s2) > 2:
                        conds[cond] = {"N": len(s2), "meanCT": statistics.mean(r['ct'] for r in s2), "meanRT": statistics.mean(r[f'rt{expno}'] for r in s2), "r": pearson([r['ct'] for r in s2], [r[f'rt{expno}'] for r in s2])}
                        print(f"    {cond}: N={len(s2)} meanCT={conds[cond]['meanCT']:.2f} meanRT={conds[cond]['meanRT']:.0f} r={conds[cond]['r']:.2f}")
                summary[name][scope][f"exp{expno}"] = {"N": len(sub), "r": r_all, "cond": conds}
    json.dump(rec, open(f"{OUT}/repro2023_{name}_items_ct.json", "w"), indent=1)
json.dump(summary, open(f"{OUT}/repro2023_summary.json", "w"), indent=1)
miss_p = sorted({i['prime'] for i in items if not i['prime_in_lex']}); miss_t = sorted({i['target'] for i in items if not i['target_in_lex']})
print(f"\nmissing primes ({len(miss_p)}):", " ".join(miss_p)); print(f"missing targets ({len(miss_t)}):", " ".join(miss_t))
PY

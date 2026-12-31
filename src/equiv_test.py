"""Compare response cycles of multilink_np with the Java release.
Usage: python equiv_test.py <example_dir> <jar> <workdir>"""
import sys, os, csv, json, random, subprocess, time
from multilink_np import Params, Network, parse_input_line

ex, jar, work = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(work, exist_ok=True)
LEX = f"{ex}/Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv"

def java_run(name, pool, inputs, params_sed=None):
    d = f"{work}/{name}"; os.makedirs(d, exist_ok=True)
    for f in ["Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv", "associations.txt"]:
        if not os.path.exists(f"{d}/{f}"): os.symlink(os.path.abspath(f"{ex}/{f}"), f"{d}/{f}")
    pj = json.load(open(f"{ex}/parameters.json"))
    if params_sed: pj.update(params_sed)
    json.dump(pj, open(f"{d}/parameters.json", "w"), indent=1)
    open(f"{d}/input.txt", "w").write("\n".join(inputs) + "\n")
    json.dump({"parametersFile": "parameters.json", "lexiconFile": "Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv",
               "associationsFile": "associations.txt", "associationsRefLang": "English:O", "commentToken": "//", "dataSeparatorToken": ",",
               "taskInputArgs": pool, "taskOutputArgs": pool, "inputFile": "input.txt", "outputFile": "output.csv", "matrixFiles": "",
               "numberOfCycles": 40, "task": "LeD", "criterion": "Threshold",
               "charts": {"displayCharts": False, "orthography": False, "phonology": False, "semantics": False, "language": False, "numItems": 0}},
              open(f"{d}/settings.json", "w"), indent=1)
    t0 = time.time()
    subprocess.run(["java", "-Djava.awt.headless=true", "-cp", os.path.abspath(jar), "nl.ru.donders.multilink.run.ModelTUI", "settings.json"],
                   cwd=d, stdout=open(f"{d}/run.log", "w"), stderr=subprocess.STDOUT, check=False)
    res = {}
    for line in open(f"{d}/output.csv", encoding="utf-8"):
        line = line.rstrip("\n")
        if not line or line.startswith("Stimulus,"): continue
        parts = line.split(","); out, pool_, cyc = parts[-3], parts[-2], parts[-1]
        res[",".join(parts[:-3])] = (out, float(cyc) if cyc else 0.0)
    return res, time.time() - t0

random.seed(20261126)
rows = [r for r in csv.DictReader(open(LEX, encoding="utf-8-sig")) if not r["Exclude"].startswith("//")]
en = [r["English:O"].strip() for r in rows if r["English:O"].strip()]
nl = [r["Dutch:O"].strip() for r in rows if r["Dutch:O"].strip()]
probe_en = ["0:HOUSE", "0:HUIS,2:HOUSE", "0:TAFEL,2:HOUSE", "0:HUIS,2:#####,3:HOUSE", "0:TAFEL,2:#####,3:HOUSE", "0:HUIS,3:HOUSE",
            "0:DOG", "0:HOND,2:DOG", "0:STOEL,2:DOG", "0:MILK", "0:MELK,2:MILK", "0:BOEK,2:MILK", "0:#####", "0:#####,2:HOUSE"]
probe_nl = ["0:HUIS", "0:HOUSE,2:HUIS", "0:TABLE,2:HUIS", "0:HOUSE,2:#####,3:HUIS", "0:HOND", "0:DOG,2:HOND", "0:MELK", "0:MILK,2:MELK"]
rand_en = [f"0:{w}" for w in random.sample(en, 100)] + [f"0:{random.choice(nl)},2:{w}" for w in random.sample(en, 100)]
rand_nl = [f"0:{w}" for w in random.sample(nl, 60)] + [f"0:{random.choice(en)},2:{w}" for w in random.sample(nl, 60)]
repro = [l.strip() for l in open(f"{work}/../repro2023/input_all.txt")] if os.path.exists(f"{work}/../repro2023/input_all.txt") else []

sets = [("EN_std", "English:O", probe_en + rand_en + repro, None),
        ("NL_std", "Dutch:O", probe_nl + rand_nl, None),
        ("EN_LI", "English:O", probe_en + rand_en[:60], {"connectionParameters": {**json.load(open(f"{ex}/parameters.json"))["connectionParameters"], "OO_gamma": -0.0001, "PP_gamma": -0.0001, "SS_gamma": -0.0001}})]

report = {}
for name, pool, inputs, psed in sets:
    jres, jt = java_run(name, pool, inputs, psed)
    p = Params.from_json(f"{work}/{name}/parameters.json")
    net = Network(p); t0 = time.time(); net.build_from_lexicon(LEX); bt = time.time() - t0
    t0 = time.time(); diffs = []; mism = []
    for line in inputs:
        h = net.run(parse_input_line(line, 40), 40); out, cyc = net.threshold_response(h, [pool])
        jo, jc = jres.get(line, ("?", float("nan")))
        d = abs(cyc - jc) if out == "YES" and jo == "YES" else (0.0 if out == jo else float("inf"))
        diffs.append(d)
        if d > 1e-6: mism.append((line, out, cyc, jo, jc))
    nt = time.time() - t0
    report[name] = {"n_inputs": len(inputs), "max_abs_diff": max(diffs), "n_mismatch": len(mism), "java_s": jt, "np_build_s": bt, "np_run_s": nt,
                    "mismatches": mism[:20]}
    print(f"{name}: n={len(inputs)} max|Δcycle|={max(diffs):.3e} mismatches={len(mism)} | java {jt:.1f}s, numpy build {bt:.2f}s run {nt:.2f}s ({nt/len(inputs)*1000:.1f} ms/trial)")
    for m in mism[:10]: print("   ", m)
json.dump(report, open(f"{work}/equiv_report.json", "w"), indent=1)
print("PASS" if all(r["n_mismatch"] == 0 for r in report.values()) else "FAIL")

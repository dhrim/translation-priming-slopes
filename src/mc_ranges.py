"""Points classified as inside, borderline or outside, and ranges of T3."""
import json
import pandas as pd
from paths import RES
E = RES + "/"
Z = 1.96
KEY = ["j", "g", "st", "beta"]

def targets():
    return {t["name"]: t for t in json.load(open(E + "targets.json", encoding="utf-8"))}

def classify(d, t):
    lo1, hi1 = d.T1 - Z * d.mcse_T1, d.T1 + Z * d.mcse_T1
    lo2, hi2 = d.T2 - Z * d.mcse_T2, d.T2 + Z * d.mcse_T2
    a1, b1, a2, b2 = t["T1"] - 3, t["T1"] + 3, t["T2"] - 3, t["T2"] + 3
    inc = (lo1 >= a1) & (hi1 <= b1) & (lo2 >= a2) & (hi2 <= b2)
    exc = (hi1 < a1) | (lo1 > b1) | (hi2 < a2) | (lo2 > b2)
    return d.assign(mc_class=["include" if i else ("exclude" if e else "borderline") for i, e in zip(inc, exc)])

def b_main():
    """Composite-reference B points: confirm.csv extremes plus border.csv candidates, duplicates (same j, g, st, beta) removed."""
    cf = pd.read_csv(E + "confirm.csv"); cf = cf[(cf.target == "main_44_11") & (cf.cell == "B-B")]
    bd = pd.read_csv(E + "border.csv")
    return pd.concat([bd, cf.drop(columns=["target", "cell"])]).drop_duplicates(subset=KEY, keep="first")

def line(label, d):
    i, b = d[d.mc_class == "include"], d[d.mc_class == "borderline"]
    s = f"{label}: n {len(d)}, include {len(i)}"
    if len(i): s += f", T3 {i.T3.min():.4f} to {i.T3.max():.4f}"
    if len(b): s += f" | borderline {len(b)}, T3 {b.T3.min():.4f} to {b.T3.max():.4f}"
    return s

def report():
    tg = targets(); cf = pd.read_csv(E + "confirm.csv")
    print(line("B border candidates (border.csv)", classify(pd.read_csv(E + "border.csv"), tg["main_44_11"])))
    print(line("main_44_11 B (confirm + border, deduplicated)", classify(b_main(), tg["main_44_11"])))
    for nm in tg:
        d = cf[(cf.target == nm) & (cf.cell == "S-B")]
        if len(d): print(line(f"{nm} S", classify(d, tg[nm])))
        if nm != "main_44_11":
            d = cf[(cf.target == nm) & (cf.cell == "B-B")]
            if len(d): print(line(f"{nm} B", classify(d, tg[nm])))
    alt = classify(pd.read_csv(E + "confirm_alt.csv"), tg["main_44_11"])
    for cut in (0.10, 0.20):
        print(line(f"main_44_11 B-R (errors <= {cut:.2f})", alt[alt.to1c <= cut]))

if __name__ == "__main__":
    report()

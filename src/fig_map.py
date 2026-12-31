"""Figure 1 and Figure S3.
Usage: python fig_map.py <out.png> [--all]"""
import sys, json
import pandas as pd, matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import mc_ranges as mc


def draw(ALL=False):
    MAIN = "main_44_11"
    plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = True
    X = mc.E.rstrip("/")
    mp = pd.read_csv(f"{X}/map.csv"); mp = mp[~mp.cell.str.endswith("_null")].dropna(subset=["T1", "T2", "T3"])
    tg = json.load(open(f"{X}/targets.json")); tg = tg if ALL else [t for t in tg if t["name"] == MAIN]
    cf = pd.read_csv(f"{X}/confirm.csv"); TG = mc.targets()
    HUM = {MAIN: (-0.019, 0.0127, "Composite reference\n(44, 11)"), "oguz_ldt50": (-0.0069, 0.0232, "LD 50 ms\n(12.7, 11.9)"),
           "oguz_ldt83": (0.0134, 0.0240, "LD 83 ms\n(41.9, 25.9)"), "oguz_sct50": (-0.0379, 0.0247, "SC 50 ms\n(22.7, 31.0)"),
           "oguz_sct83": (-0.0386, 0.0241, "SC 83 ms\n(57.8, 43.7)")}
    COL = {"B-B": "#2f6db5", "S-B": "#d9822b"}; LAB = {"B-B": "B (L2 baseline-activation deficit)", "S-B": "S (weak semantic connection)"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.6) if ALL else (12, 4.2), gridspec_kw={"width_ratios": [1, 1.25] if ALL else [1.6, 1]})
    for c in ("S-B", "B-B"):
        d = mp[mp.cell == c]; a.scatter(d.T1, d.T2, s=9, alpha=.35, color=COL[c], label=LAB[c], lw=0)
    for t in tg:
        a.add_patch(Rectangle((t["T1"] - 3, t["T2"] - 3), 6, 6, fill=False, ec="k", lw=1.2))
        dx, dy, ha = {"oguz_ldt50": (-3.5, 4, "left"), MAIN: (3.5, -5.5, "left")}.get(t["name"], (3.5, 1, "left"))
        a.annotate(HUM[t["name"]][2].replace("\n", " "), (t["T1"] + dx, t["T2"] + dy), fontsize=8, ha=ha, bbox=dict(fc="white", ec="none", alpha=.8, pad=1))
    a.set_xlabel("L1–L2 priming T1 (ms)"); a.set_ylabel("L2–L1 priming T2 (ms)"); a.set_title("(a) Priming effects each implementation can produce", loc="left")
    a.legend(loc="upper left", fontsize=9, markerscale=2, frameon=False); a.set_xlim(-2, 90); a.set_ylim(0, 50 if ALL else 30)
    def rng(name, c):
        d = mc.b_main() if (name == MAIN and c == "B-B") else cf[(cf.target == name) & (cf.cell == c)]
        if len(d): d = mc.classify(d, TG[name]); d = d[d.mc_class == "include"]
        if len(d): return d.T3.min(), d.T3.max(), True
        t = TG[name]; d = mp[(mp.cell == c) & (abs(mp.T1 - t["T1"]) <= 3) & (abs(mp.T2 - t["T2"]) <= 3)]
        return (d.T3.min(), d.T3.max(), False) if len(d) else None
    names = [t["name"] for t in tg]; y = list(range(len(names)))[::-1]
    for yi, nm in zip(y, names):
        for off, c in ((0.15, "B-B"), (-0.15, "S-B")):
            r = rng(nm, c)
            if r: b.plot([r[0], r[1]], [yi + off] * 2, color=COL[c], lw=7, solid_capstyle="butt", alpha=1 if r[2] else .5); pass
            else: b.text(0.03, yi + off, "no point within ±3 ms", color=COL[c], fontsize=8, va="center")
        m, se, _ = HUM[nm]; b.errorbar(m, yi, xerr=1.96 * se, fmt="o", color="k", ms=5, capsize=3, lw=1)
    b.axvline(0, color="gray", lw=.8, ls=":"); b.set_yticks(y); b.set_title("(b) Slope range with both priming effects matched", loc="left")
    b.set_xlabel("L2–L1 proficiency slope T3 (orderNorm;\nnegative = more priming at higher proficiency)", fontsize=9)
    if ALL:
        b.set_ylim(-0.5, len(names) - 0.5); b.set_xlim(-0.1, 0.07); b.set_yticklabels([HUM[n][2] for n in names], fontsize=8.5)
        b.plot([], [], color=COL["B-B"], lw=7, label="B"); b.plot([], [], color=COL["S-B"], lw=7, label="S"); b.errorbar([], [], xerr=[], fmt="o", color="k", label="Human value (95% interval)")
        b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=8.5, frameon=False)
    else:
        b.set_xlim(-0.08, 0.025); b.set_yticks([]); b.set_ylim(-0.6, 0.6)
        ar = mc.classify(pd.read_csv(f"{X}/confirm_alt.csv"), TG[MAIN]); ar = ar[(ar.mc_class == "include") & (ar.to1c <= .10)]; pass
        b.plot([ar.T3.min(), ar.T3.max()], [0.32] * 2, color="#8fb8e6", lw=7, solid_capstyle="butt")
        b.text(ar.T3.max() + 0.002, 0.32, "B-R (exploratory)", color="#5a8fc9", fontsize=9, va="center", fontweight="bold")
        for c, off in (("B-B", 0.15), ("S-B", -0.15)): b.text(rng(MAIN, c)[1] + 0.002, off, c[0], color=COL[c], fontsize=10, va="center", fontweight="bold")
        b.text(HUM[MAIN][0], 0.04, "Human value (95% interval)", fontsize=8.5, ha="center", va="bottom")
    plt.tight_layout(); return fig


if __name__ == "__main__":
    matplotlib.use("Agg")
    draw("--all" in sys.argv).savefig(sys.argv[1], dpi=600)

# Proficiency slopes reachable with both priming effects matched

Dohyoung Rim (Independent Researcher, Seoul, South Korea; ORCID [0000-0003-2022-6333](https://orcid.org/0000-0003-2022-6333))

Code and results for the article "Proficiency slopes reachable with both priming effects matched: Two implementations of translation priming asymmetry in a Multilink-inspired testbed", a simulation study that asks whether the proficiency slope of L2–L1 translation priming can separate a baseline-activation account from a semantic-connection account. Both accounts are implemented in a testbed based on Multilink v2.2.0 and matched on priming in both directions.

**[`reproduce.ipynb`](reproduce.ipynb) shows the results.** Its saved output contains Tables 1–4, Figure 1, Figure S3, the simplified rules of Appendix S2 and the main values given in the text.

## Read this first: one input must be requested from its authors

The slopes depend on an orderNorm transformation of RT that was fitted to the trial data of Oğuz and Kırkıcı (2026, *Bilingualism: Language and Cognition*, https://doi.org/10.1017/S1366728926101679). **These data are not public. They must be requested from the authors of that article**, and neither the data nor the fitted transformation is included here.

| | With the data of Oğuz and Kırkıcı | Without them |
|---|---|---|
| Transformation used | the one in the article | a substitute, fitted automatically to the public RTs of Chaouch-Orozco et al. (2021) |
| All code runs | yes | yes |
| T1 and T2 (priming effects in ms) | as reported | as reported (they do not use the transformation) |
| T3 and the L1–L2 slope | as reported | **approximate** |

The substitute is there so that every step can be run; it does not replace the original for checking the reported slopes. At the two points of the quick check below (40 seeds each), T3 was:

| Point | Original transformation (reported) | Substitute |
|---|---|---|
| B | −0.0166 | −0.0154 |
| S | −0.0715 | −0.0663 |

Because calibration uses T3, a full rerun with the substitute can also select different calibrated points.

To use the original transformation, obtain the trial data, apply the exclusions of the article, keep all trials with RTs between 200 and 2000 ms (including incorrect responses), save them as a CSV file and run

```bash
Rscript src/fit_ordernorm.R <trimmed.csv> <RT column> data/orderNorm_original.rds
```

All scripts use `data/orderNorm_original.rds` when it exists.

## Steps

Requirements: Linux and [conda](https://conda-forge.org/) (or mamba). Run all commands from the repository root.

```bash
# 1. Software (Python 3.11, R 4.5.3, Java 11, with the package versions used for the article)
conda env create -f environment.yml
conda activate tps

# 2. Public inputs: Multilink v2.2.0 and three open data sets (SHA-256 checked)
bash src/get_inputs.sh

# 3. Tables and figures from the stored results
jupyter nbconvert --to notebook --execute reproduce.ipynb --output-dir work --output check.ipynb

# 4. Is the numpy network the same as the Java release? (416 inputs, or 528 as part of step 6; ends with PASS)
python src/equiv_test.py multilink/release/simulations/example multilink/release/multilink-v2.2.0.jar work/equiv

# 5. Quick check: rerun simulations and compare them with the reported values, seed by seed
bash src/quick_check.sh 4 2      # 4 parallel processes, 2 seeds

# 6. Everything from the beginning
bash src/run_all.sh 64           # 64 parallel processes
```

| Step | Time |
|---|---|
| 3. Notebook | about a minute |
| 4. Comparison with Java | about 5 minutes |
| 5. Quick check, 2 seeds (8 simulated studies) | about 4 minutes with 4 processes |
| 5. Quick check, 40 seeds (160 simulated studies) | about 10 minutes with 48 processes |
| 6. Full computation (about 98,500 simulated studies) | estimated 3,000–4,000 core-hours, or two to three days with 64 processes |

**Why there is a quick check.** The full computation needs a large server. The quick check instead reruns the points with the steepest slope of B and of S at the composite reference point, which carry the main result, using the same seeds as the article. T1 and T2 should agree with `results/quick_check_reference.csv` to rounding error. T3 should also agree with the original transformation and is approximate with the substitute. The slope from a few seeds is noisy; use `bash src/quick_check.sh <parallel> 40` to obtain the means in the article.

`run_all.sh` writes to `results_rerun/` and leaves `results/` unchanged. It can be stopped and started again; finished simulations are kept in `work/`. To show the rerun results in the notebook, set `RESULTS`:

```bash
RESULTS=$PWD/results_rerun jupyter nbconvert --to notebook --execute reproduce.ipynb --output-dir work --output rerun.ipynb
```

## Contents

| Path | Contents |
|---|---|
| `reproduce.ipynb` | Tables and figures, with output |
| `results/` | Point-level results read by the notebook |
| `src/multilink_np.py` | Numpy re-implementation of the Multilink dynamics |
| `src/testbed.py`, `src/simulate.py` | Semantic features, the mechanisms, and one simulated study |
| `src/summarize.R`, `src/summarize_study.R` | Mixed models for one simulated study |
| `src/calibration.py`, `src/rules.py` | Calibration in 180 settings; Tables 1 and 2, Appendix S2 |
| `src/explore_*.py`, `src/confirm_alt.py`, `src/mc_ranges.py` | Reachable slopes with both priming effects matched; Figure 1, Table 3 |
| `src/cause_*.py`, `src/alt_ana.py` | Cause of the B boundary (Section 3.4) |
| `src/floor_sens.py`, `src/rt697.py` | Sensitivity to the activation floor and to the control RT |
| `src/disc.py`, `src/disc_by_strength.py`, `src/s12_reach.py`, `src/why_sign.py` | Classification (Table 4) and the L1–L2 slope |
| `src/variance_components.R`, `src/dijkstra2023.sh` | Variance components from public data; check against Dijkstra et al. (2023) |

Names used in the code and the result files:

| Code | Article |
|---|---|
| `B-B` | B, lower resting activation of L2 words (floor −0.2) |
| `S-B` | S, weaker semantic connections of L2 words |
| `B-R` | B-R, as B with the floor lowered to −0.4 |
| `B-I` | B-I, reduced input to L2 words |
| `N` | network without a deficit |
| `T1`, `T2`, `T3` | L1–L2 priming (ms), L2–L1 priming (ms), proficiency slope of L2–L1 priming |
| `S12` | proficiency slope of L1–L2 priming |
| `g`, `st`, `beta` | semantic-path gain *g*, strength of the deficit (δ₀ or *w*₀), mapping slope β |
| `to1c` | error rate in the L1–L2 control condition |

## License

The code is released under the MIT License. Multilink is a separate work with its own license; see `THIRD_PARTY_NOTICES.md`. The data sets fetched by `src/get_inputs.sh` belong to their authors.

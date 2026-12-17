# HLLH: change point detection in heterogeneous high-dimensional data

Code and data for

> S. Li, J. Huang and L. Zhu. *Component-wise Localization and Aggregation of Change Points in Heterogeneous High-Dimensional Data.*

HLLH locates multiple change points in the mean of an *n* × *p* data matrix. It has two stages:

1. **First stage.** In each component it runs a moving-sum (MOSUM) detector with a componentwise threshold and ridge-ratio screening (IDEA, Algorithms 1 and 2), and then combines the estimated positions with a histogram-based aggregation (HbAG, Algorithm 3).
2. **Second stage.** It repeats the component-wise detection at a lower threshold to find changes that are weak in every component (Algorithm 4), calibrated by an AR-sieve row permutation that preserves dependence across components and over time.

**All simulations and data analyses in the paper were computed in R**, including HLLH itself (`R/hllh.R`) and every competing method; the tables and figures are produced with the Python scripts in `python/`. Each simulation setting uses 200 replications.

## Quick start

```r
# R >= 4.1; packages for the competing methods: see "Requirements"
source("R/hllh.R")
X <- matrix(rnorm(500 * 100), 500, 100); X[251:500, 1:5] <- X[251:500, 1:5] + 2
hllh(X)$full          # change points: index of the first observation of each new segment
hllh(X)$first         # first stage only
```

To print the true change points and the estimates of HLLH, ECP, KCPA, SBS, INSPECT, ESAC and GEOCMP on two generated data sets (the realization of the motivating example in Table 1 and a heavy-tailed design), run:

```
Rscript R/demo.R
```

The default settings of `hllh()` are those of the paper:

| Setting | Default |
|---|---|
| Window | αₙ = ⌊0.7 (n log n)^{1/2}⌋ |
| Ridge-ratio threshold | d = 0.4 |
| Truncation level | c₁,ₗ = 2 τ̂ₗ {log(np)/αₙ}^{1/2} |
| HbAG | N_min = 2 (argument `tau`), w_n = ⌊αₙ/4⌋ (argument `h`) |
| Second stage | AR sieve with order ≤ 12, B = 100 resamples, level β = 0.05 |

Other settings are passed as arguments (see the header of `R/hllh.R`) or, in the simulation scripts, as method strings such as `"HLLH:alpha=30"`, `"HLLH:kappa=1.5"` or `"HLLH:kmax=0,resid=first"`.

**Notation.** In the code, the argument `tau` is the HbAG count threshold $N_{\min}$ of the paper, `h` is the HbAG window $w_n$, and `gamma` (R; `level` in the Python functions) is the level $\beta$ of the second stage.

**Convention.** A change point *z* is the 1-based index of the first observation of the new segment. Competing methods report locations in different conventions. `R/check_conventions.R` measures the offset of each method (`results_R/offsets.csv`), and every script converts the output to this convention before evaluation.

## Reproducing the paper

All commands are run from the repository directory. `run.sh` is the single entry point:

```
bash run.sh <phase>     # K=<cores per R process> (default nproc-2), REPS=<replications> (default 200)
```

Every unit of work writes `done/<unit>.done` when it finishes. Rerunning a phase skips finished units, and an interrupted unit resumes at the first setting that is not yet in its result file.

| Paper | Phase / script | Output (results_R/) | Results shipped in |
|---|---|---|---|
| Check of `R/hllh.R` against the Python reference | `check` (`verify/verify_hllh.R`) | `verify_hllh.csv` | `results/realdata/` |
| Table 1 (motivating example); Suppl. Table S1 (200 realizations) | `toy` (`R/toy_example.R`, checked by `verify/verify_toy.R`) | `toy_example*.csv` | `results/motivating_example/` |
| Section 6, Tables 3–5; Suppl. Section S4 (Tables S2–S4) | `main` | `new_*.csv`, `new5000_*.csv` | `results/simulations/` |
| Suppl. Section S5 (Tables S6–S13, Figure S1: Studies 1–3, calibrated jumps, grid, heterogeneous noise, cross-sectional dependence, null, size of the second stage) | `supp` | `original_*`, `calibrated_*`, `grid_*`, `hetero_*`, `crossdep_*`, `null_*`, `size_*` | `results/simulations/` |
| Suppl. Figure S2 (window αₙ, Section S6.1) | `supp` | `alpha_*.csv` | `results/simulations/` |
| Suppl. Sections S6.1 (tuning parameters, Table S14) and S6.2 (GARCH, long memory, Table S15) | `supp` | `sens_*`, `garch_*` | `results/simulations/` |
| Section 7.1, Table 6 (MIT Reality Mining) | `mit_eeg` (`R/realdata_mit.R`) | `realdata_mit*.csv` | `results/realdata/` |
| Section 7.2, Table 7 (CHB-MIT EEG) | `mit_eeg` (`R/realdata_eeg.R`) | `realdata_eeg*.csv` | `results/realdata/` |
| Suppl. Section S7, Table S16 (DJIA) | `djia` (`R/realdata_competitors.R`) | `realdata_competitors.csv` | `results/simulations/` |

Tables and figures are made from the result files with Python 3 (numpy, scipy, pandas, matplotlib):

| Output | Command |
|---|---|
| LaTeX tables of Section 6 (Tables 3–5) and Suppl. Sections S4–S6; Suppl. Figures S1–S2 | `RESULTS=results/simulations bash run.sh tables`, which runs `python/make_sec6_tables.py` and `python/make_supp_tables.py` |
| Figures 1–5 of the main text (illustrations; Figure 1 has two panels) | `python3 python/make_illustrations.py OUTDIR` |
| Suppl. Figure S3 (DJIA) | `python3 python/make_fig_djia.py data/DJIA_weekly.csv results/simulations/realdata_competitors.csv fig_djia.pdf` |

Run on the shipped results, these commands reproduce the tables and figures in the paper exactly. Tables 1, 2, 6 and 7 of the main text and Tables S1, S5 and S16 of the Supplementary Material are short and were typed: Tables 1, 6, 7, S1 and S16 from the CSV files listed above, and Tables 2 and S5 from the definitions in the paper (they contain no results).

Running times quoted in the paper are the `sec_per_rep` column of the result files and are indicative only, because the runs were spread over several machines.

### Reproducibility

- Replicate *r* of a setting uses `set.seed(code * 1000 + r)`, where `code` depends only on the setting (group, design, noise, change configuration, n, p). It does not depend on the method, the number of cores or the order of the runs, so **all methods are applied to the same 200 data sets**.
- The random parts of the methods run after this seed. These are the second-stage permutations of HLLH, the permutation test of ECP and the bootstrap of SBS. INSPECT's Monte Carlo threshold uses its own fixed seed. Real data use `set.seed(2026)` before each method. The motivating example uses `set.seed(2026)` for its single realization (Table 1), `set.seed(2027)` before each method, and `set.seed(200000 + r)` for realization *r* of Table S1.
- With the same versions of R and of the packages, the results are reproduced to the last digit. The versions used are in `results/simulations/versions.txt`: R 4.1.2, ecp 3.1.6, InspectChangepoint 1.2, changepoint.geo 1.0.3, HDCD 1.1, hdbinseg 1.0.1. Do not change `RNGkind()`.

### Verification of the R implementation

`python/hllh.py` and `python/lrv.py` are the reference implementation. `R/hllh.R` is a line-by-line port. `python/make_reference.py` wrote the reference outputs in `verify/` for ten data sets: simulated designs, DJIA, the MIT network and one EEG recording. `verify/verify_hllh.R` runs the R code on the same data with the same permutations and compares:

- scales;
- component estimates of both stages;
- residuals and AR coefficients;
- resampled window counts;
- the change points of the first stage and of the full procedure.

Nine cases agree in every quantity. In the MIT network (case 8, reported as `PASS*`), the resampled window counts differ in a few resamples because the 0/1 data produce exactly tied moving-sum maxima, which R and Python break differently. The scales, component estimates and change points are identical.

## Data

| File | Content | Source |
|---|---|---|
| `data/DJIA_weekly.csv` | weekly log returns of 29 DJIA stocks, 1990-04-16 to 2012-01-30 (1138 weeks) | the `DJIA` data of the R package **ecp** (James and Matteson, 2014); `R/export_djia.R` checks the file against it |
| `data/mit/mit_daily.rds` (`.npz` for Python), `date_index.csv` | MIT Reality Mining daily proximity networks, 93 subjects, 314 days with records between 2004-08-23 and 2005-07-14 | MIT Reality Mining study (Eagle and Pentland, 2006); adapted from `mit.csv` in the supplementary material of Zhang et al. (2024), *J. Comput. Graph. Statist.* 33(2), 515–524, [doi:10.6084/m9.figshare.23866868.v2](https://doi.org/10.6084/m9.figshare.23866868.v2), licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); changes and rebuild below |
| `data/mit/reference_dates.csv` | nine MIT 2004–05 academic calendar transitions, fixed before the analysis | MIT academic calendar |
| `data/eeg/seizures.csv`, `chb01-summary.txt` | seizure onsets and ends of patient chb01 | CHB-MIT Scalp EEG Database (Shoeb, 2009; Goldberger et al., 2000), PhysioNet, licensed ODC-By 1.0 |
| `data/eeg/*.edf` | the seven chb01 recordings with a seizure (not included, ~270 MB) | download with `bash data/eeg/download_eeg.sh` from PhysioNet |

**EEG recordings.** Only Table 7 (`R/realdata_eeg.R`, phase `mit_eeg`) needs the EEG recordings; download them first with `bash data/eeg/download_eeg.sh`. The check of `R/hllh.R` (`verify/verify_hllh.R`) and `python/make_reference.py` use the stored features of recording chb01_03 (`verify/eeg_features_chb01_03.csv`) and run without the download.

**Rebuilding the MIT data.** Download `mit.csv` ([figshare file 41862884](https://ndownloader.figshare.com/files/41862884), 84 MB) to `data/mit/build/raw/mit.csv` and run `python3 data/mit/build/process_mit.py` (NumPy), which checks the MD5 of the file and writes `data/mit/build/processed/`; `Rscript data/mit/build/export_rds.R` then writes the R version. The arrays are identical to those in `data/mit/`.

**MIT data: source, licence and changes.** The proximity records were collected in the MIT Reality Mining study (Eagle, N. and Pentland, A. (2006), Reality mining: sensing complex social systems, *Personal and Ubiquitous Computing* 10(4), 255–268, [doi:10.1007/s00779-005-0046-3](https://doi.org/10.1007/s00779-005-0046-3)). The files in `data/mit/` are adapted from `mit.csv` of Zhang et al. (2024), distributed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/), and are redistributed under the same licence. Changes made to `mit.csv` (all in `data/mit/build/process_mit.py`): the 93 subjects are the nonzero source IDs, ordered by ID; records are restricted to 2004-08-23 to 2005-07-14 and assigned to the calendar day of their timestamp; each day becomes a binary, symmetric 93 × 93 adjacency matrix (an edge if the two subjects have at least one contact record that day), with self-contacts removed; days without any record are omitted (314 days remain); the matrices are also stored vectorized. No other information is added. The original data contain no names, only numeric subject IDs.

EEG features (`R/eeg_features.R`) are computed in base R. The script reads the EDF files directly and, for every one-second window and each of 21 channels, computes log10(mean power + 1) of the Hann-windowed periodogram in the bands 1–4, 4–8, 8–13, 13–30 and 30–55 Hz. Two channels are dropped because they duplicate others: P7-T7 is the negative of T7-P7, and the second T8-P8 repeats the first. This gives p = 105.

## Repository layout

```
run.sh                  entry point (phases setup, check, smoke, main, supp, djia, mit_eeg, toy, tables, status)
R/hllh.R                HLLH (method, defaults of the paper)
R/demo.R                demonstration: true change points, then all methods
R/methods.R             wrappers for the competing methods; HLLH variants given as strings
R/run_competitors.R     one method on one group of simulation settings
R/gen_designs.R         data generators; R/designs_list.R setting lists; R/metrics.R evaluation measures
R/toy_example.R         motivating example (Table 1, Suppl. Table S1)
R/realdata_mit.R, R/realdata_eeg.R, R/eeg_features.R, R/realdata_competitors.R, R/export_djia.R   real data
R/check_*.R, R/compare_generators.R   checks of conventions and generators
verify/                 reference outputs and verify_hllh.R
python/                 reference implementation (hllh.py, lrv.py); Python versions of the data generators and
                        evaluation measures, of which R/gen_designs.R and R/metrics.R are line-by-line translations
                        (python/check_generators.py compares the generators of Section 6 and Studies 1-3);
                        table and figure scripts
data/                   DJIA, MIT (with build/ to rebuild it from the original file), EEG annotations and download script
results/simulations/    simulation results (Section 6, Supplementary Sections S4-S6), DJIA, offsets, generator checks, versions
results/realdata/       MIT, EEG, check of R/hllh.R against the Python reference
results/motivating_example/  Table 1 and Table S1: reference/ holds the results reported in the paper;
                        the other files and logs/ are a rerun of R/toy_example.R, identical to reference/
```

## Requirements

- **R ≥ 4.1** with the packages **ecp**, **InspectChangepoint**, **changepoint.geo**, **HDCD**, **hdbinseg** and **jsonlite**. `R/hllh.R` itself uses base R only. Check the installation with `bash run.sh setup`.
- **Python 3** with numpy, scipy, pandas and matplotlib, for the tables, figures and reference implementation only.
- Cost: one HLLH replicate with n = 500 and p = 1000 takes about 15 s on one core. SBS and ECP are much slower, so the full simulation study needs a multi-core machine.

## Citation and licence

Please cite the paper above. Cite the data sources listed under "Data" when you use the data.

The code is released under the MIT License (see `LICENSE`). The data in `data/` keep the licences of their sources listed under "Data".

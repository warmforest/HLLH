#!/usr/bin/env bash
# Single entry point for all computations of the paper.  Everything runs in R.
#   bash run.sh <phase>     phases: setup check smoke main djia supp mit_eeg toy tables status
#   K=<cores>   cores per R process (default: nproc - 2)
#   REPS=<N>    replications per setting (default 200)
# Each unit of work (one method on one group of settings) writes done/<unit>.done when it is
# finished; rerunning a phase skips finished units, and an interrupted unit resumes at the first
# setting that is not yet in its result file.  Results are reproducible: replicate r of a setting
# always uses the same seed, whatever the number of cores, the order of the runs or the method.
set -u
cd "$(dirname "$0")"
K=${K:-$(( $(nproc) > 3 ? $(nproc) - 2 : 1 ))}
REPS=${REPS:-200}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p results_R logs done
ts () { date '+%F %T'; }
safe () { echo "$1" | sed 's/[^A-Za-z0-9._-]/_/g'; }

unit () {   # name command...   (marker done/<name>.done, log logs/<name>.log)
  local name; name=$(safe "$1"); shift
  if [ -f "done/$name.done" ]; then echo "[skip] $name"; return 0; fi
  echo "[$(ts)] start $name"
  if "$@" > "logs/$name.log" 2>&1; then touch "done/$name.done"; echo "[$(ts)] done  $name"
  else echo "[$(ts)] FAILED $name (see logs/$name.log)"; return 1; fi
}

run_group () {  # group cores [extra options...] -- methods...
  local g=$1 cores=$2; shift 2
  local opts=()
  while [ "$#" -gt 0 ] && [ "$1" != "--" ]; do opts+=("$1"); shift; done
  shift
  local tag; tag=$(safe "${opts[*]:-all}" | sed -E 's/^-+//; s/_-+/_/g')
  for M in "$@"; do
    local f; f=$(safe "$M")
    local suffix=""; [ "${#opts[@]}" -gt 0 ] && suffix="_$tag"
    unit "${g}${suffix}_$f" Rscript R/run_competitors.R --group "$g" --method "$M" --reps "$REPS" --cores "$cores" \
      "${opts[@]}" --out "results_R/${g}${suffix}_$f.csv"
  done
}

ALL="HLLH_first HLLH ESAC INSPECT SBS GEOCMP ECP"

case "${1:-}" in
setup)
  Rscript -e 'pk <- c("ecp","InspectChangepoint","changepoint.geo","HDCD","hdbinseg","jsonlite"); m <- pk[!sapply(pk, requireNamespace, quietly=TRUE)]; if (length(m)) {cat("missing R packages:", m, "\n"); quit(status=1)} else cat("R packages ok\n")'
  Rscript -e 'for (p in c("ecp","InspectChangepoint","changepoint.geo","HDCD","hdbinseg")) cat(p, as.character(packageVersion(p)), "\n"); cat(R.version.string, "\n"); cat("RNG:", RNGkind(), "\n")' | tee results_R/versions.txt
  echo "cores: $(nproc), K = $K, REPS = $REPS"; free -g | head -2; df -h . | tail -1
  ;;
check)
  unit verify_hllh Rscript verify/verify_hllh.R; cat logs/verify_hllh.log
  unit check_offsets Rscript R/check_conventions.R && cat results_R/offsets.csv
  unit check_gen_R Rscript R/check_generators.R
  [ -f results_R/gen_check_py.csv ] || cp results/simulations/gen_check_py.csv results_R/
  unit check_gen_compare Rscript R/compare_generators.R && tail -20 logs/check_gen_compare.log
  unit check_esac Rscript -e 'source("R/gen_designs.R"); source("R/methods.R"); set.seed(1)
    for (nz in c("G-iid","t5","t3","G-ar","equi0.3")) { K <- sapply(1:10, function(r) { d <- gen_new(500, 1000, nz, 0, 0); length(m_ESAC(d$X)) })
      cat(sprintf("ESAC, %s, no change, n=500, p=1000: Khat over 10 reps = %s\n", nz, paste(K, collapse=" "))) }' \
    && cat logs/check_esac.log
  ;;
smoke)    # 2 replications of every kind of run, into /tmp; also prints seconds per replicate
  set -e
  for M in HLLH ESAC INSPECT SBS GEOCMP ECP ESAC_oracle; do
    Rscript R/run_competitors.R --group new --method "$M" --reps 2 --cores 2 --n 500 --dep G-iid,t3,G-ar --out "/tmp/smoke_new_$M.csv"
  done
  Rscript R/run_competitors.R --group garch --method HLLH --reps 2 --cores 2 --out /tmp/smoke_garch.csv
  Rscript R/run_competitors.R --group sens --method "HLLH:kmax=0,resid=first" --reps 2 --cores 2 --out /tmp/smoke_sens.csv
  Rscript R/run_competitors.R --group original --method HLLH --reps 2 --cores 2 --p 100 --n 250 --out /tmp/smoke_orig.csv
  echo "smoke test passed"
  ;;
main)     # Section 6 of the paper: blocks E1-E6 (p = 1000) and E6 with p = 5000
  run_group new "$K" -- $ALL ESAC_oracle
  run_group new5000 "$K" -- $ALL ESAC_oracle
  ;;
mit_eeg)  # Section 7: MIT networks and CHB-MIT EEG, all methods
  unit verify_hllh Rscript verify/verify_hllh.R; tail -3 logs/verify_hllh.log
  if ! grep -q "ALL CASES PASS" logs/verify_hllh.log; then echo "verification failed: stop"; exit 1; fi
  [ -f results_R/offsets.csv ] || unit check_offsets Rscript R/check_conventions.R
  unit mit Rscript R/realdata_mit.R && tail -12 logs/mit.log
  for f in chb01_03 chb01_04 chb01_15 chb01_16 chb01_18 chb01_21 chb01_26; do
    [ -f "data/eeg/$f.edf" ] || { echo "EEG recordings not found (data/eeg/$f.edf): run bash data/eeg/download_eeg.sh"; exit 1; }
  done
  unit eeg Rscript R/realdata_eeg.R && tail -12 logs/eeg.log
  ;;
toy)      # motivating example (Table 1, Table S1), checked against results/motivating_example/reference
  [ -f results_R/offsets.csv ] || unit check_offsets Rscript R/check_conventions.R
  unit toy_example env TOY_REPS=200 K="$K" Rscript R/toy_example.R && tail -12 logs/toy_example.log
  unit verify_toy Rscript verify/verify_toy.R && cat logs/verify_toy.log
  if ! grep -q "TOY EXAMPLE REPRODUCED" logs/verify_toy.log; then echo "toy example not reproduced: stop"; exit 1; fi
  ;;
djia)     # Supplementary Section S7: DJIA, HLLH and the competing methods
  unit djia_check Rscript R/export_djia.R && cat logs/djia_check.log
  unit djia Rscript R/realdata_competitors.R && cat logs/djia.log
  ;;
supp)     # Supplementary Material
  for a in 12 15 18 21 24 26; do run_group alpha "$K" --n 250 -- "HLLH:alpha=$a"; done
  for a in 21 25 29 33 36 39 42 45 48; do run_group alpha "$K" --n 500 -- "HLLH:alpha=$a"; done
  run_group sens "$K" -- HLLH "HLLH:c=0.5" "HLLH:c=0.9" "HLLH:d=0.3" "HLLH:d=0.5" "HLLH:kappa=1.5" "HLLH:kappa=3" \
    "HLLH:tau=3" "HLLH:gamma=0.01" "HLLH:gamma=0.1" "HLLH:B=50" "HLLH:B=200" "HLLH:kmax=0" "HLLH:kmax=4" "HLLH:resid=first"
  run_group size "$K" -- HLLH_first "HLLH:kmax=0,resid=first" HLLH
  run_group garch "$K" -- HLLH_first HLLH
  for g in grid hetero crossdep null calibrated; do run_group "$g" "$K" -- $ALL; done
  run_group original "$K" -- $ALL
  ;;
tables)   # optional (python3 with numpy, pandas, matplotlib): LaTeX tables of Section 6 and the Supplementary Material
  D=${RESULTS:-results_R}
  python3 -I python/make_sec6_tables.py tables "$D"/new_*.csv "$D"/new5000_*.csv
  python3 -I python/make_supp_tables.py "$D" tables
  ls -l tables
  ;;
status)
  echo "finished units: $(ls done | wc -l)"; ls done | sed 's/\.done$//' | tr '\n' ' '; echo
  echo; echo "running R processes: $(pgrep -fc 'R/run_competitors.R')"
  for f in $(ls -t logs/*.log 2>/dev/null | head -4); do echo "== $f"; tail -2 "$f"; done
  grep -l "Error\|failures" logs/*.log 2>/dev/null | head -20 | sed 's/^/check: /'
  uptime
  ;;
*)
  sed -n 2,10p "$0"; exit 1;;
esac

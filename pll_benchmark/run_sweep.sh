#!/usr/bin/env bash
#
# BEAGLE vs libpll-2 full-traversal benchmark sweep (likelihood_benchmark).
# Every run times 100 full post-order traversals of a random rooted tree with
# 1,024 taxa; alignments of 32 to 16,384 sites (powers of 2); libpll then
# BEAGLE, scaling none and scaled; JC69, then GY94 (61-state codons). The whole
# list runs 3 times. Build first (make), then on a native x86_64 machine:
#
#   docker run --rm -v "$PWD":/data -w /data pll-beagle:latest ./run_sweep.sh
#
# Output in results/: sweep_<host>_<stamp>.{csv,log} (JC69) and
# sweep_codon_<host>_<stamp>.{csv,log} (GY94). The lnL is computed but not
# checked, so any non-zero exit is a failure.

set -u
mkdir -p results
tag="$(hostname -s)_$(date +%Y%m%d_%H%M%S)"
nfail=0

# run one benchmark, appending its output to $LOG; a non-zero exit is a failure
run() {
    echo "rep $rep: $*"
    echo "### rep $rep: $*" >> "$LOG"
    "$@" >> "$LOG" 2>&1 || { nfail=$((nfail + 1)); echo "FAILED: $*" >&2; }
}

for rep in 1 2 3; do

# ---- JC69 ----
LOG=results/sweep_$tag.log
for sites in 32 64 128 256 512 1024 2048 4096 8192 16384; do
    run ./likelihood_benchmark --model jc69 --lib pll    --scaling none   --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model jc69 --lib beagle --scaling none   --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model jc69 --lib pll    --scaling scaled --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model jc69 --lib beagle --scaling scaled --taxa 1024 --sites $sites --reps 100
done

# ---- GY94 ----
LOG=results/sweep_codon_$tag.log
for sites in 32 64 128 256 512 1024 2048 4096 8192 16384; do
    run ./likelihood_benchmark --model gy94 --lib pll    --scaling none   --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model gy94 --lib beagle --scaling none   --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model gy94 --lib pll    --scaling scaled --taxa 1024 --sites $sites --reps 100
    run ./likelihood_benchmark --model gy94 --lib beagle --scaling scaled --taxa 1024 --sites $sites --reps 100
done

done

# each CSV: the benchmark's header once, then every data row, without the
# leading "CSV," tag the benchmark uses to mark these lines in its output
for name in sweep_$tag sweep_codon_$tag; do
    { grep -m1 '^CSV,lib,' results/$name.log
      grep -E '^CSV,(beagle|pll),' results/$name.log; } | cut -d, -f2- > results/$name.csv
done

echo "failures: $nfail"
echo "results: results/sweep_$tag.csv results/sweep_codon_$tag.csv"
[ "$nfail" -eq 0 ]

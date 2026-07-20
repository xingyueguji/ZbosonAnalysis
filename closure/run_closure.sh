#!/bin/bash
# =============================================================================
# run_closure.sh — drive the standalone closure study end-to-end.
# =============================================================================
# Stages (all outputs under output/closure/):
#   1. make_closure_ratio.C      zero-centered 41x41 BW ratio grid (5 MeV steps)
#   2. build_closure_template.C  inclusive (0-100%) PbPb template grid  [slow]
#   3. make_pp_mc_v1.C           pp MC v1 full-chain inclusive spectrum
#   4. closure_fits.C            both closure chi2 scans + plots + summary
#   5. closure_summary.C         TGraphErrors summary of all best-fit points
#
# Usage:  bash closure/run_closure.sh          # all five stages
#         bash closure/run_closure.sh 3 4      # just the listed stages
# =============================================================================
set -uo pipefail

cd "$(dirname "$0")"
LOG_DIR="../output/closure/logs"
mkdir -p "$LOG_DIR"

run_stage() {
    local macro="$1"
    local log="$LOG_DIR/${macro%.C}.log"
    echo "=== root -b -q -l '${macro}+'  (log: $log)"
    if ! root -b -q -l "${macro}+" 2>&1 | tee "$log"; then
        echo "!!! $macro failed — see $log" >&2
        exit 1
    fi
}

STAGES=("${@}")
[ ${#STAGES[@]} -eq 0 ] && STAGES=(1 2 3 4 5)

for st in "${STAGES[@]}"; do
    case "$st" in
        1) run_stage make_closure_ratio.C ;;
        2) run_stage build_closure_template.C ;;
        3) run_stage make_pp_mc_v1.C ;;
        4) run_stage closure_fits.C ;;
        5) run_stage closure_summary.C ;;
        *) echo "unknown stage: $st" >&2; exit 1 ;;
    esac
done
echo "=== closure study done — see ../output/closure/"

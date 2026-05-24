#!/usr/bin/env bash
# =============================================================================
# Zanalysis pipeline walkthrough
# =============================================================================
#
# This script is the canonical guided tour of the Z boson analysis pipeline.
# Each stage is one shell function with:
#   - a comment describing what it does
#   - INPUTS:  files it reads
#   - OUTPUTS: files it writes
#   - the actual command(s) to run
#   - [OLD] or [NEW] marker:
#       [OLD] = still points at the original macro in ~/ZBoson_18, ~/bwgaus,
#               or ~/pp_18 (untouched until that stage is migrated)
#       [NEW] = migrated into this repo
#
# Usage:
#   bash walkthrough.sh                 # list all stages
#   bash walkthrough.sh --all           # run every stage in order
#   bash walkthrough.sh <stage_name>    # run one stage (full name or number)
#
# Example:
#   bash walkthrough.sh 01              # runs stage_01_pbpb_efficiency
#   bash walkthrough.sh pbpb_efficiency # same thing
# =============================================================================

set -e
set -u
set -o pipefail

# -------- paths to the (still-untouched) old folders --------------------------
ZBOSON_18="${HOME}/ZBoson_18"
BWGAUS="${HOME}/bwgaus"
PP_18="${HOME}/pp_18"
ZANALYSIS="${HOME}/Zanalysis"
OUTPUT="${ZANALYSIS}/output"

# -------- helpers -------------------------------------------------------------
run_root() {
    # Run a ROOT macro in batch mode. First arg = working dir, second = macro.
    local dir="$1"; shift
    local macro="$1"; shift
    echo ">> cd $dir && root -b -q -l \"$macro\" $*"
    ( cd "$dir" && root -b -q -l "$macro" "$@" )
}

banner() {
    echo
    echo "============================================================"
    echo "  $*"
    echo "============================================================"
}

# =============================================================================
# STAGE 01 — PbPb MC efficiency  [OLD]
# -----------------------------------------------------------------------------
# Computes the 2D (pT × |y|) reconstruction efficiency for Z→μμ in PbPb MC,
# split into 11 centrality bins. Output is used to correct PbPb data later.
#
# INPUTS:  PbPb MC ntuples (paths hardcoded inside the macro)
# OUTPUTS: $ZBOSON_18/rootfile/mc_eff.root
# =============================================================================
stage_01_pbpb_efficiency() {
    banner "01 PbPb MC efficiency  [OLD: ZBoson_18/get_mc_eff.C]"
    run_root "$ZBOSON_18" "get_mc_eff.C"
}

# =============================================================================
# STAGE 02 — PbPb backgrounds (signal + W + ttbar)  [OLD]
# -----------------------------------------------------------------------------
# Skims signal Z→μμ MC and the W and ttbar backgrounds. Produces the per-event
# weighted histograms that feed both the template factory and the fits.
#
# INPUTS:  PbPb MC ntuples (signal, W, tt)
# OUTPUTS: $ZBOSON_18/rootfile/mc_signal.root, mc_w.root, mc_tt.root
# =============================================================================
stage_02_pbpb_backgrounds() {
    banner "02 PbPb backgrounds  [OLD: ZBoson_18/get_all_bk_mc.C]"
    run_root "$ZBOSON_18" "get_all_bk_mc.C"
}

# =============================================================================
# STAGE 03 — PbPb data skim + weights  [OLD]
# -----------------------------------------------------------------------------
# Reads PbPb data ntuples, applies TnP scale factors, vz / centrality
# reweighting and pT-spectrum reweighting; writes opposite-sign and same-sign
# histograms used by every downstream fit.
#
# INPUTS:  PbPb data ntuples, mc_eff.root, TnP weights
# OUTPUTS: $ZBOSON_18/rootfile/data_file.root
# =============================================================================
stage_03_pbpb_data() {
    banner "03 PbPb data skim + weights  [OLD: ZBoson_18/get_data.C]"
    run_root "$ZBOSON_18" "get_data.C"
}

# =============================================================================
# STAGE 04 — PbPb same-sign background  [OLD]
# -----------------------------------------------------------------------------
# Fits the same-sign dimuon distribution to extract the combinatorial /
# QCD-fake background shape that gets subtracted from the OS data.
#
# INPUTS:  $ZBOSON_18/rootfile/data_file.root
# OUTPUTS: $ZBOSON_18/rootfile/ss_bk.root (or equivalent)
# =============================================================================
stage_04_pbpb_ssbkg() {
    banner "04 PbPb same-sign background  [OLD: ZBoson_18/get_ss_bk.C]"
    run_root "$ZBOSON_18" "get_ss_bk.C"
}

# =============================================================================
# STAGE 05 — PbPb MC fit  [OLD]
# -----------------------------------------------------------------------------
# Fits the MC reco mass spectrum with a BW⊗(Crystal Ball) signal + bkg in each
# centrality bin. Produces the *nominal* template shape parameters.
#
# INPUTS:  mc_signal.root
# OUTPUTS: PbPb MC fit parameters (used as starting point for data fit and
#          for the ratio grid in bwgaus)
# =============================================================================
stage_05_pbpb_fit_mc() {
    banner "05 PbPb MC fit  [OLD: ZBoson_18/get_fit_mc.C]"
    run_root "$ZBOSON_18" "get_fit_mc.C"
}

# =============================================================================
# STAGE 06 — PbPb data fit  [OLD]
# -----------------------------------------------------------------------------
# Nominal fit to PbPb data using the MC-derived signal shape. Reports the
# fitted Δm / Δσ per centrality bin — this is the *coarse* answer before the
# ratio-grid χ² scan refines it.
#
# INPUTS:  data_file.root, MC fit results
# OUTPUTS: PbPb data fit results in $ZBOSON_18/fitresultplot/, fitresultmc/
# =============================================================================
stage_06_pbpb_fit_data() {
    banner "06 PbPb data fit  [OLD: ZBoson_18/get_fit.C]"
    run_root "$ZBOSON_18" "get_fit.C"
}

# =============================================================================
# STAGE 07 — PbPb templates with all systematic variants  [OLD]
# -----------------------------------------------------------------------------
# Master template factory: produces the per-systematic, per-centrality MC
# templates that get fed to the final χ² scan. Variants currently include
# nominal, TnP up/down, acoupling up/down, mass-range, HF up/down, etc.
#
# NOTE — this is the macro that takes (type, version) parameters. The
# "version" and large `type` switch is a major target for the refactor:
# we want a single table-driven loop, not a 26-way switch.
#
# INPUTS:  PbPb MC after stage 02
# OUTPUTS: $ZBOSON_18/rootfile/mc_signal.root with keys
#          template_FA_<variant>_<i_shift>_<i_smear>_<cent>
# =============================================================================
stage_07_pbpb_templates() {
    banner "07 PbPb templates  [OLD: ZBoson_18/get_all_bk_mc_template.C]"
    # default args; the macro currently accepts (int type, int version).
    run_root "$ZBOSON_18" "get_all_bk_mc_template.C"
}

# =============================================================================
# STAGE 08 — pp data skim  [OLD]
# -----------------------------------------------------------------------------
# Skims raw pp data ntuples and writes per-event mass histograms.
# (The isolation-cut variant — pp_with_iso.C — is intentionally NOT used here;
#  that workflow lives elsewhere and is dead in this repo.)
#
# INPUTS:  pp data ntuples
# OUTPUTS: $PP_18/new_pp_data_file_stability_readonly.root (or similar)
# =============================================================================
stage_08_pp_skim_data() {
    banner "08 pp data skim  [OLD: pp_18/skimdata.C]"
    run_root "$PP_18" "skimdata.C"
}

# =============================================================================
# STAGE 09 — pp MC skim  [OLD]
# -----------------------------------------------------------------------------
# Skims pp MC ntuples for the signal Z→μμ sample, producing the inputs that
# feed the pp fit and the pp leg of the ratio scan.
#
# INPUTS:  pp MC ntuples
# OUTPUTS: pp MC histograms used by stage 11 (fit) and stage 12 (coarse scan)
# =============================================================================
stage_09_pp_skim_mc() {
    banner "09 pp MC skim  [OLD: pp_18/skimmc.C]"
    run_root "$PP_18" "skimmc.C"
}

# =============================================================================
# STAGE 10 — pp pT reweighting  [OLD]
# -----------------------------------------------------------------------------
# Computes the pT (and 2D pT-vs-y) reweighting needed so MC matches data
# in the kinematic shapes. Produces the weight functions / histograms used
# when filling MC templates.
#
# INPUTS:  outputs of stages 08, 09
# OUTPUTS: pT-weight ROOT files
# =============================================================================
stage_10_pp_reweight() {
    banner "10 pp pT reweighting  [OLD: pp_18/pTreweight*.C]"
    run_root "$PP_18" "pTreweight.C"
    run_root "$PP_18" "pTreweight_mc.C"
    run_root "$PP_18" "pTreweight_2D.C"
    run_root "$PP_18" "pTreweight_2D_mc.C"
}

# =============================================================================
# STAGE 11 — pp + PbPb nominal mass fit  [OLD]
# -----------------------------------------------------------------------------
# RooFit BW⊗CB + exp background fit to data, both for pp (fit.C) and the
# heavy-ion centrality slices (fit_HI.C). Produces the seed Δm, Δσ values
# used to centre the coarse χ² scan in stage 12.
#
# INPUTS:  skimmed data + MC, pT weights
# OUTPUTS: fit-result ROOT files / plots
# =============================================================================
stage_11_pp_fit() {
    banner "11 pp + PbPb nominal mass fit  [OLD: pp_18/fit.C, fit_HI.C]"
    run_root "$PP_18" "fit.C"
    run_root "$PP_18" "fit_HI.C"
}

# =============================================================================
# STAGE 12 — coarse (Δm, Δσ) χ² scan to find ratio-grid bounds  [OLD]
# -----------------------------------------------------------------------------
# Runs a wide (Δm, Δσ) χ² scan on PbPb and pp data/MC. The output is a set of
# text files in $PP_18/zoomin/version_X/ that bwgaus reads to know which
# region of (Δm, Δσ) to densely sample in stages 13–14.
#
# ORDER NOTE: this MUST run before stages 13 and 14.
#
# INPUTS:  data + MC templates from earlier stages
# OUTPUTS: $PP_18/zoomin/version_X/{PbPb_FA_*,pp_FA_*}.txt (scan bounds)
# =============================================================================
stage_12_coarse_scan() {
    banner "12 coarse (Δm,Δσ) scan  [OLD: pp_18/get_scan_on_PbPb_and_pp_*.C]"
    run_root "$PP_18" "get_scan_on_PbPb_and_pp_data.C"
    run_root "$PP_18" "get_scan_on_PbPb_and_pp_mc.C"
}

# =============================================================================
# STAGE 13 — PbPb ratio grid (zoom-in)  [OLD]
# -----------------------------------------------------------------------------
# Generates the densely sampled grid of BW⊗Gauss deformation ratios per
# PbPb centrality bin, using the bounds written by stage 12. Each ratio is a
# TF1 stored as Compare_shift_{i}_smear_{j} inside a per-bin ROOT file.
#
# INPUTS:  $PP_18/zoomin/version_X/*.txt (bounds)
# OUTPUTS: $BWGAUS/zoomin/version_X/*.root (TF1 grids)
# =============================================================================
stage_13_ratios_pbpb() {
    banner "13 PbPb ratio grid  [OLD: bwgaus/run_ratio_zoomed_in.C]"
    run_root "$BWGAUS" "run_ratio_zoomed_in.C"
}

# =============================================================================
# STAGE 14 — pp ratio grid (zoom-in)  [OLD]
# -----------------------------------------------------------------------------
# Same as stage 13 but for the pp inclusive sample.
#
# INPUTS:  $PP_18/zoomin/version_X/pp_FA_*.txt
# OUTPUTS: $BWGAUS/zoomin_pp/version_X/*.root
# =============================================================================
stage_14_ratios_pp() {
    banner "14 pp ratio grid  [OLD: bwgaus/run_ratio_zoomed_in_pp.C]"
    run_root "$BWGAUS" "run_ratio_zoomed_in_pp.C"
}

# =============================================================================
# STAGE 15 — fine χ² scan using the ratio grids  [OLD]
# -----------------------------------------------------------------------------
# Refined (Δm, Δσ) χ² scan: for every (shift_i, smear_j) point in the grid,
# multiply the nominal MC template by the bwgaus ratio TF1 and compare to data.
# Produces 2D χ² histograms (per centrality + pp) from which contours are
# extracted.
#
# KNOWN BUG (to fix during migration): chisquaretest.h crashes when a new
# systematic `type` is added because the corresponding zoomin ratio file is
# missing — Get(...) returns nullptr and is dereferenced. Fix: presence-check
# the file/key and emit a clear error, and make the variant list table-driven.
#
# INPUTS:  bwgaus grids, PbPb templates, pp templates, data
# OUTPUTS: 2D χ² ROOT histograms (per scenario)
# =============================================================================
stage_15_fine_chi2() {
    banner "15 fine χ² scan  [OLD: pp_18/run_chi2.C]"
    run_root "$PP_18" "run_chi2.C"
}

# =============================================================================
# STAGE 16 — combine contours  [OLD]
# -----------------------------------------------------------------------------
# Extracts 1σ (Δχ²=1) and 2σ (Δχ²=4) contours from the 2D χ² histograms and
# combines them into the ellipse plots used in the result figures.
#
# INPUTS:  2D χ² histograms from stage 15
# OUTPUTS: $PP_18/contourrootfile/everything.root (contour TGraphs)
# =============================================================================
stage_16_contours() {
    banner "16 combine contours  [OLD: pp_18/get_combined_contour.C]"
    run_root "$PP_18" "get_combined_contour.C"
}

# =============================================================================
# STAGE 17 — systematics  [OLD]
# -----------------------------------------------------------------------------
# Re-runs the χ² + contour chain for every systematic variant (TnP up/down,
# acoupling up/down, mass-range, etc.) and builds the systematic-uncertainty
# bands and stacked summary plots.
#
# INPUTS:  per-variant outputs from stages 07, 13-16
# OUTPUTS: $PP_18/systematic/*.png, error bands
# =============================================================================
stage_17_systematics() {
    banner "17 systematics  [OLD: pp_18/get_systematic.C + _stack.C]"
    run_root "$PP_18" "get_systematic.C"
    run_root "$PP_18" "get_systematic_stack.C"
}

# =============================================================================
# STAGE 18 — final plots + theory overlay  [OLD]
# -----------------------------------------------------------------------------
# Renders the publication-quality result plots (stat + syst boxes) and
# overlays theory predictions (Add_theory_prediction.C).
#
# INPUTS:  contour file, systematic bands
# OUTPUTS: $PP_18/All_plots_version_*.root, final_plot_with_theory/
# =============================================================================
stage_18_final_plots() {
    banner "18 final plots  [OLD: pp_18/get_final_plots.C + Add_theory_prediction.C]"
    run_root "$PP_18" "get_final_plots.C"
    run_root "$PP_18" "Add_theory_prediction.C"
}

# =============================================================================
# Dispatch
# =============================================================================
ALL_STAGES=(
    stage_01_pbpb_efficiency
    stage_02_pbpb_backgrounds
    stage_03_pbpb_data
    stage_04_pbpb_ssbkg
    stage_05_pbpb_fit_mc
    stage_06_pbpb_fit_data
    stage_07_pbpb_templates
    stage_08_pp_skim_data
    stage_09_pp_skim_mc
    stage_10_pp_reweight
    stage_11_pp_fit
    stage_12_coarse_scan
    stage_13_ratios_pbpb
    stage_14_ratios_pp
    stage_15_fine_chi2
    stage_16_contours
    stage_17_systematics
    stage_18_final_plots
)

list_stages() {
    echo "Zanalysis pipeline — stages (run order):"
    echo
    for s in "${ALL_STAGES[@]}"; do
        # show: "  01  pbpb_efficiency  [OLD: ...]"
        local num="${s#stage_}"; num="${num%%_*}"
        local name="${s#stage_${num}_}"
        printf "  %s  %-22s  %s\n" "$num" "$name" "$(short_marker "$s")"
    done
    echo
    echo "Run one:    bash walkthrough.sh <number-or-name>"
    echo "Run all:    bash walkthrough.sh --all"
}

short_marker() {
    # crude: scrape the [OLD: ...] tag from the banner line of each stage
    grep -oE '\[(OLD|NEW)[^]]*\]' <<<"$(declare -f "$1")" | head -1
}

run_one() {
    local target="$1"
    for s in "${ALL_STAGES[@]}"; do
        if [[ "$s" == *"$target"* ]] || [[ "$s" == "stage_${target}"* ]]; then
            "$s"
            return
        fi
    done
    echo "ERROR: no stage matches '$target'" >&2
    list_stages
    exit 1
}

main() {
    if [[ $# -eq 0 ]]; then
        list_stages
        return
    fi
    if [[ "$1" == "--all" ]]; then
        for s in "${ALL_STAGES[@]}"; do "$s"; done
        return
    fi
    run_one "$1"
}

main "$@"

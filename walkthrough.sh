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
#               or ~/pp_18 (those folders stay untouched during migration —
#               we only COPY files into this repo, never edit the originals)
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

# -------- paths to the (untouched) old folders -------------------------------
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
# STAGE 01 — PbPb MC efficiency  [NEW]
# -----------------------------------------------------------------------------
# Computes the 2D (rapidity × pT) reconstruction efficiency for Z→μμ in PbPb
# MC, split into 11 centrality bins. Also writes 6 systematic variants (TnP
# up/down, acoupling up/down, no-SF nominal/up/down). Output is used to
# correct PbPb data later.
#
# INPUTS:  PbPb MC ntuples (paths inside pbpb/MC_18.h);
#          pbpb/WeightsAndEfficiencies_Z2mummu/{vz,centralityFlattening,
#          ptSpectrumReweighting}.root
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/mc_eff.root
# =============================================================================
stage_01_pbpb_efficiency() {
    banner "01 PbPb MC efficiency  [NEW: pbpb/efficiency.C]"
    run_root "$ZANALYSIS/pbpb" "efficiency.C"
}

# =============================================================================
# STAGE 02 — PbPb backgrounds (signal + W + ttbar)  [OLD]
# -----------------------------------------------------------------------------
# Skims signal Z→μμ MC and the W and ttbar backgrounds. Produces the per-event
# weighted histograms that feed both the template factory and the fits.
#
# INPUTS:  PbPb MC ntuples (signal, W, tt)
# OUTPUTS: $ZBOSON_18/rootfile/{mc_signal,mc_w,mc_tt}.root
# =============================================================================
stage_02_pbpb_backgrounds() {
    banner "02 PbPb backgrounds  [NEW: pbpb/backgrounds.C]"
    # Loop over signal (opt=1), W (opt=2), ttbar (opt=3)
    run_root "$ZANALYSIS/pbpb" "backgrounds.C(1)"
    run_root "$ZANALYSIS/pbpb" "backgrounds.C(2)"
    run_root "$ZANALYSIS/pbpb" "backgrounds.C(3)"
}

# =============================================================================
# STAGE 03 — PbPb normalize  [OLD]
# -----------------------------------------------------------------------------
# Normalizes the raw signal + background histograms produced by stage 02,
# building the per-variant normalized inputs that the template factory
# (stage 06) reads. The old run_all.C only orchestrated this step
# (plot_normalize 1..8), nothing else.
#
# INPUTS:  outputs of stage 02
# OUTPUTS: normalized histograms in $ZBOSON_18/rootfile/normalized/...
#          (will move under $ZANALYSIS/output/pbpb/rootfile/normalized/ when
#          migrated)
# =============================================================================
stage_03_pbpb_normalize() {
    banner "03 PbPb normalize  [NEW: pbpb/normalize.C (called 1..8)]"
    # Old run_all.C ran plot_normalize(1) ... plot_normalize(8) sequentially.
    for opt in 1 2 3 4 5 6 7 8; do
        run_root "$ZANALYSIS/pbpb" "normalize.C($opt)"
    done
}

# =============================================================================
# STAGE 04 — PbPb data skim + weights  [OLD]
# -----------------------------------------------------------------------------
# Reads PbPb data ntuples, applies TnP scale factors, vz / centrality
# reweighting and pT-spectrum reweighting; writes opposite-sign and same-sign
# histograms used by every downstream fit.
#
# INPUTS:  PbPb data ntuples, mc_eff.root, TnP weights
# OUTPUTS: $ZBOSON_18/rootfile/data_file.root
# =============================================================================
stage_04_pbpb_data() {
    banner "04 PbPb data skim + weights  [NEW: pbpb/data_skim.C]"
    run_root "$ZANALYSIS/pbpb" "data_skim.C"
}

# =============================================================================
# STAGE 05 — PbPb same-sign background  [OLD]
# -----------------------------------------------------------------------------
# Fits the same-sign dimuon distribution to extract the combinatorial /
# QCD-fake background shape that gets subtracted from the OS data.
#
# INPUTS:  $ZBOSON_18/rootfile/data_file.root
# OUTPUTS: $ZBOSON_18/rootfile/ss_bk.root (or equivalent)
# =============================================================================
stage_05_pbpb_ssbkg() {
    banner "05 PbPb same-sign background  [NEW: pbpb/ss_background.C]"
    run_root "$ZANALYSIS/pbpb" "ss_background.C"
}

# =============================================================================
# STAGE 06 — PbPb templates with all systematic variants  [NEW]
# -----------------------------------------------------------------------------
# Master template factory. For each variant in the canonical PbPb + pp set
# (see config/pipeline.conf), produces one template_<variant>.root file
# containing the 42 x 42 grid of per-centrality templates that the χ² scan
# (stages 13+) reads.
#
# Was a 26-way `int type` switch + 3-way `int version` switch. Now table-
# driven inside pbpb/templates.C (variant names match the output filenames).
# Includes a presence-check on each input ratio file — if a ratio is missing,
# the macro prints a clear error instead of crashing later in chisquaretest.h.
#
# INPUTS:  ratio grids from stages 11–12 (per variant);
#          PbPb MC + mc_eff.root (from stages 01, 02)
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/version_2/template_<variant>.root
#          (one file per variant; 17 canonical variants below)
# =============================================================================
stage_06_pbpb_templates() {
    banner "06 PbPb templates  [NEW: pbpb/templates.C (loops over variants)]"
    # Canonical PbPb variants (mapping to config/pipeline.conf SYSTEMATICS_PBPB):
    #   Nominal -> PbPb_zoomin_nominal
    #   nominal_nobk -> PbPb_zoomin_nominal_no_bksub
    #   Acoup/Acodown -> PbPb_zoomin_acoup / _acodown
    #   HFup/HFdown   -> PbPb_zoomin_HF_up / _HF_down
    #   tnpU/tnpD     -> PbPb_zoomin_tnpU / _tnpD
    #   massrange     -> PbPb_zoomin_nominal_range
    local PBPB_VARIANTS=(
        PbPb_zoomin_nominal
        PbPb_zoomin_nominal_no_bksub
        PbPb_zoomin_acoup
        PbPb_zoomin_acodown
        PbPb_zoomin_HF_up
        PbPb_zoomin_HF_down
        PbPb_zoomin_tnpU
        PbPb_zoomin_tnpD
        PbPb_zoomin_nominal_range
    )
    # Canonical pp variants (mapping to config/pipeline.conf SYSTEMATICS_PP):
    local PP_VARIANTS=(
        pp_zoomin_nominal
        pp_zoomin_nominal_1D_pT
        pp_zoomin_nominal_no_bksub
        pp_zoomin_nominal_range
        pp_zoomin_acoup
        pp_zoomin_acodown
        pp_zoomin_tnpU
        pp_zoomin_tnpD
    )
    for v in "${PBPB_VARIANTS[@]}" "${PP_VARIANTS[@]}"; do
        run_root "$ZANALYSIS/pbpb" "templates.C(\"$v\")"
    done
}

# =============================================================================
# STAGE 07 — pp data skim  [OLD]
# -----------------------------------------------------------------------------
# Skims raw pp data ntuples and writes per-event mass histograms.
# (pp_with_iso.C is intentionally NOT used — that workflow is dead in this
#  repo.) NOTE: pp_18/SkimNew.C is just the wrapper that loads skimdata.C.
#
# INPUTS:  pp data ntuples
# OUTPUTS: $PP_18/new_pp_data_file_stability_readonly.root (or similar)
# =============================================================================
stage_07_pp_skim_data() {
    banner "07 pp data skim  [OLD: pp_18/skimdata.C  (SkimNew.C is the runner)]"
    run_root "$PP_18" "skimdata.C"
}

# =============================================================================
# STAGE 08 — pp signal MC  [OLD]
# -----------------------------------------------------------------------------
# Generates the pp signal Z→μμ MC histograms via ppmc.C, which feeds the pp
# fit and the pp leg of the ratio scan. skimmc.C is the data-side companion.
#
# KNOWN sumw2 GAP: ppmc.C creates 11 TH1s without SetDefaultSumw2() — fix
# during pp/ migration.
#
# INPUTS:  pp MC ntuples
# OUTPUTS: pp signal MC histograms consumed by stages 09, 10, and the pp
#          template builder used by the ratios stage
# =============================================================================
stage_08_pp_signal_mc() {
    banner "08 pp signal MC  [OLD: pp_18/ppmc.C  +  pp_18/skimmc.C]"
    run_root "$PP_18" "skimmc.C"
    run_root "$PP_18" "ppmc.C"
}

# =============================================================================
# STAGE 09 — pp pT reweighting (1D and 2D)  [OLD]
# -----------------------------------------------------------------------------
# Computes the pT reweighting that makes MC kinematic shapes match data.
#
# Both 1D and 2D versions are kept: 2D is the *nominal* reweighting; 1D is
# used as a *systematic* variant (the pp `Nominal_1DpT` variant).
#
# KNOWN sumw2 GAP: pTreweight.C / pTreweight_mc.C each create 1 TH without
# SetDefaultSumw2() — fix during pp/ migration.
#
# INPUTS:  outputs of stages 07, 08
# OUTPUTS: pT-weight ROOT files (1D + 2D, data + MC)
# =============================================================================
stage_09_pp_reweight() {
    banner "09 pp pT reweighting  [OLD: pp_18/pTreweight*.C]"
    run_root "$PP_18" "pTreweight.C"        # 1D, data — systematic variant
    run_root "$PP_18" "pTreweight_mc.C"     # 1D, MC   — systematic variant
    run_root "$PP_18" "pTreweight_2D.C"     # 2D, data — nominal
    run_root "$PP_18" "pTreweight_2D_mc.C"  # 2D, MC   — nominal
}

# =============================================================================
# STAGE 10 — pp + PbPb nominal mass fit  [OLD]
# -----------------------------------------------------------------------------
# RooFit BW⊗CB + exp background fit to data, both for pp (fit.C) and the
# heavy-ion centrality slices (fit_HI.C). Whether these outputs are actually
# consumed downstream needs checking during pp/ migration — the PbPb-side
# equivalents (get_fit_mc.C / get_fit.C) turned out to be diagnostic-only.
#
# INPUTS:  skimmed data + MC, pT weights
# OUTPUTS: fit-result ROOT files / plots
# =============================================================================
stage_10_pp_fit() {
    banner "10 pp + PbPb nominal mass fit  [OLD: pp_18/fit.C, fit_HI.C]"
    run_root "$PP_18" "fit.C"
    run_root "$PP_18" "fit_HI.C"
}

# =============================================================================
# STAGE 11 — PbPb ratio grid (zoom-in)  [NEW]
# -----------------------------------------------------------------------------
# Generates the densely sampled grid of BW⊗Gauss deformation ratios per
# PbPb centrality / pT bin. Each ratio is a TF1 stored as
# Compare_shift_{i}_smear_{j} inside a per-bin ROOT file.
#
# Reads (Δm, Δσ) search bounds from text files in
# /Users/zhenghuang/pp_18/zoomin/version_X/ (still served from the old folder
# until pp/ is migrated).
#
# INPUTS:  /Users/zhenghuang/pp_18/zoomin/version_X/PbPb_FA_*.txt
# OUTPUTS: $ZANALYSIS/output/ratios/zoomin/version_X/*.root
# =============================================================================
stage_11_ratios_pbpb() {
    banner "11 PbPb ratio grid  [NEW: ratios/run_pbpb.C]"
    run_root "$ZANALYSIS/ratios" "run_pbpb.C"
}

# =============================================================================
# STAGE 12 — pp ratio grid (zoom-in)  [NEW]
# -----------------------------------------------------------------------------
# Same as stage 11 but for the pp inclusive sample.
#
# INPUTS:  /Users/zhenghuang/pp_18/zoomin/version_X/pp_FA_*.txt
# OUTPUTS: $ZANALYSIS/output/ratios/zoomin_pp/version_X/*.root
# =============================================================================
stage_12_ratios_pp() {
    banner "12 pp ratio grid  [NEW: ratios/run_pp.C]"
    run_root "$ZANALYSIS/ratios" "run_pp.C"
}

# =============================================================================
# STAGE 13 — fine χ² scan using the ratio grids  [OLD]
# -----------------------------------------------------------------------------
# Refined (Δm, Δσ) χ² scan: for every (shift_i, smear_j) point in the grid,
# multiply the nominal MC template by the bwgaus ratio TF1 and compare to data.
# Produces 2D χ² histograms (per PbPb centrality and pp).
#
# KNOWN BUG (fix during migration): chisquaretest.h crashes when a new
# systematic `type` is added because the corresponding zoomin ratio file is
# missing — Get(...) returns nullptr and is dereferenced. Fix: presence-check
# the file/key and make the variant list table-driven from pipeline.conf.
#
# INPUTS:  bwgaus grids (stages 11–12), PbPb templates (stage 06),
#          pp templates, data (stages 04, 07)
# OUTPUTS: 2D χ² ROOT histograms (per scenario, both pp and PbPb sides)
# =============================================================================
stage_13_fine_chi2() {
    banner "13 fine χ² scan  [OLD: pp_18/run_chi2.C]"
    run_root "$PP_18" "run_chi2.C"
}

# =============================================================================
# STAGE 14 — combine contours  [OLD]
# -----------------------------------------------------------------------------
# Extracts 1σ (Δχ²=1) and 2σ (Δχ²=4) contours from the 2D χ² histograms and
# combines them into the ellipse plots used in the result figures. This is
# where the pp and PbPb sides come together.
#
# INPUTS:  2D χ² histograms from stage 13
# OUTPUTS: $PP_18/contourrootfile/everything.root (contour TGraphs)
# =============================================================================
stage_14_contours() {
    banner "14 combine contours  [OLD: pp_18/get_combined_contour.C]"
    run_root "$PP_18" "get_combined_contour.C"
}

# =============================================================================
# STAGE 15 — systematics  [OLD]
# -----------------------------------------------------------------------------
# Re-runs the χ² + contour chain for every systematic variant on each side
# (PbPb and pp have different lists — see pipeline.conf) and builds the
# systematic-uncertainty bands. The two sides are unified at the pp-minus-PbPb
# difference step.
#
# INPUTS:  per-variant outputs from stages 06, 11–14
# OUTPUTS: $PP_18/systematic/*.png, error bands
# =============================================================================
stage_15_systematics() {
    banner "15 systematics  [OLD: pp_18/get_systematic.C + _stack.C]"
    run_root "$PP_18" "get_systematic.C"
    run_root "$PP_18" "get_systematic_stack.C"
}

# =============================================================================
# STAGE 16 — final plots + theory overlay  [OLD]
# -----------------------------------------------------------------------------
# Renders the publication-quality result plots (stat + syst boxes) and
# overlays theory predictions (Add_theory_prediction.C).
#
# INPUTS:  contour file, systematic bands
# OUTPUTS: $PP_18/All_plots_version_*.root, final_plot_with_theory/
# =============================================================================
stage_16_final_plots() {
    banner "16 final plots  [OLD: pp_18/get_final_plots.C + Add_theory_prediction.C]"
    run_root "$PP_18" "get_final_plots.C"
    run_root "$PP_18" "Add_theory_prediction.C"
}

# =============================================================================
# Dispatch
# =============================================================================
ALL_STAGES=(
    stage_01_pbpb_efficiency
    stage_02_pbpb_backgrounds
    stage_03_pbpb_normalize
    stage_04_pbpb_data
    stage_05_pbpb_ssbkg
    stage_06_pbpb_templates
    stage_07_pp_skim_data
    stage_08_pp_signal_mc
    stage_09_pp_reweight
    stage_10_pp_fit
    stage_11_ratios_pbpb
    stage_12_ratios_pp
    stage_13_fine_chi2
    stage_14_contours
    stage_15_systematics
    stage_16_final_plots
)

list_stages() {
    echo "Zanalysis pipeline — stages (run order):"
    echo
    for s in "${ALL_STAGES[@]}"; do
        local num="${s#stage_}"; num="${num%%_*}"
        local name="${s#stage_${num}_}"
        printf "  %s  %-22s  %s\n" "$num" "$name" "$(short_marker "$s")"
    done
    echo
    echo "Run one:    bash walkthrough.sh <number-or-name>"
    echo "Run all:    bash walkthrough.sh --all"
}

short_marker() {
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

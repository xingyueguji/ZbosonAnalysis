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
#   bash walkthrough.sh --converge      # two-pass run of stages 01-09 to
#                                       # produce + apply the pT weights
#                                       # (see "First-iteration semantics")
#   bash walkthrough.sh <stage_name>    # run one stage (full name or number)
#
# Example:
#   bash walkthrough.sh 01              # runs stage_01_pbpb_efficiency
#   bash walkthrough.sh pbpb_efficiency # same thing
#
# First-iteration semantics for the pT reweighting:
#   Stages 07 and 08 read FA_ratio_fit / FA_2D_ratio_{data,mc} from
#   pT_file.root and mc_pTratio.root respectively. Those keys are produced
#   by stage 09 — so on the *very first* run against an empty
#   $ZANALYSIS/output/, stages 07/08 fall back to weight = 1 and print a
#   "first iteration" message. `--converge` automates the two-pass
#   sequence: pass 1 runs 01-09 (07/08 with weight=1), pass 2 re-runs
#   07-09 with the real fits now in place. Downstream stages (10-15) are
#   not part of --converge — run them via --all or individually once you
#   have the converged weights.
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

# Dispatch a list of variant names through templates.C, optionally in parallel.
#
# Usage:  _run_templates_parallel <variant1> <variant2> ...
# Env:    JOBS=N  — parallelism (default 8, tuned for an Apple M4 Pro;
#                   override per-run, e.g. JOBS=1 for serial, JOBS=12 for max).
#
# When JOBS > 1, the first variant runs serially to let ACLiC build
# templates_C.so (otherwise concurrent builds race on the same .so file).
# Remaining variants are dispatched with bounded-N concurrency, each
# writing its console output to output/pbpb/template_logs/<variant>.log.
# Failures are logged but do not abort the batch.
_run_templates_parallel() {
    local jobs="${JOBS:-8}"
    local variants=("$@")
    if (( ${#variants[@]} == 0 )); then return; fi

    if (( jobs <= 1 )); then
        for v in "${variants[@]}"; do
            run_root "$ZANALYSIS/pbpb" "templates.C(\"$v\")"
        done
        return
    fi

    local log_dir="${OUTPUT}/pbpb/template_logs"
    mkdir -p "$log_dir"

    echo "[parallel] warmup compile (variant: ${variants[0]}) — building templates_C.so once"
    run_root "$ZANALYSIS/pbpb" "templates.C(\"${variants[0]}\")"

    echo "[parallel] dispatching ${#variants[@]} variants, JOBS=$jobs (per-variant logs: $log_dir/)"
    local pids=()
    for v in "${variants[@]:1}"; do
        ( run_root "$ZANALYSIS/pbpb" "templates.C(\"$v\")" > "$log_dir/$v.log" 2>&1 \
              && echo "  [ok]   $v" \
              || echo "  [FAIL] $v -- see $log_dir/$v.log" ) &
        pids+=($!)
        while (( ${#pids[@]} >= jobs )); do
            wait "${pids[0]}" || true
            pids=("${pids[@]:1}")
        done
    done
    wait
    echo "[parallel] done."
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
# STAGE 03 — PbPb data skim + weights  [NEW]
# -----------------------------------------------------------------------------
# Reads PbPb data ntuples, applies TnP scale factors, vz / centrality
# reweighting and pT-spectrum reweighting; writes opposite-sign and same-sign
# histograms used by every downstream fit.
#
# Moved before normalize: normalize (now stage 05) reads data_file.root
# produced here. The original ordering had normalize before data + ss_bkg,
# which only worked if data_file.root happened to exist from a prior run.
#
# INPUTS:  PbPb data ntuples,
#          $ZANALYSIS/output/pbpb/rootfile/mc_eff.root (from stage 01),
#          PP_COS_FIT_DIR + "data.root" (cos-fit phi-flatten input),
#          TnP weights (pbpb/header/)
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/data_file.root
#          $ZANALYSIS/output/pbpb/rootfile/pT_file.root
# =============================================================================
stage_03_pbpb_data() {
    banner "03 PbPb data skim + weights  [NEW: pbpb/data_skim.C]"
    run_root "$ZANALYSIS/pbpb" "data_skim.C"
}

# =============================================================================
# STAGE 04 — PbPb same-sign background  [NEW]
# -----------------------------------------------------------------------------
# Builds the per-cent same-sign / opposite-sign ratio from MC + data, and
# appends the samesign_FA_<variant>_<cent> histograms into mc_signal.root
# (UPDATE mode). normalize (stage 05) reads those keys when subtracting the
# combinatorial / QCD-fake background from the OS data.
#
# Moved before normalize for the same reason as stage 03.
#
# INPUTS:  $ZANALYSIS/output/pbpb/rootfile/mc_signal.root (from stage 02; UPDATE)
#          $ZANALYSIS/output/pbpb/rootfile/data_file.root  (from stage 03)
# OUTPUTS: samesign_FA_<variant>_<cent> keys appended into mc_signal.root
# =============================================================================
stage_04_pbpb_ssbkg() {
    banner "04 PbPb same-sign background  [NEW: pbpb/ss_background.C]"
    run_root "$ZANALYSIS/pbpb" "ss_background.C"
}

# =============================================================================
# STAGE 05 — PbPb normalize  [NEW]
# -----------------------------------------------------------------------------
# Normalizes signal + W + ttbar MC + data into the per-variant FA_<variant>.root
# files the χ² scan consumes. Reads outputs of stages 02 (mc_signal/mc_w/mc_tt),
# 03 (data_file), and 04 (samesign_FA_* keys appended to mc_signal). All three
# upstream stages must complete first — otherwise normalize would crash on
# missing files / missing keys.
#
# INPUTS:  $ZANALYSIS/output/pbpb/rootfile/mc_signal.root  (stages 02 + 04)
#          $ZANALYSIS/output/pbpb/rootfile/mc_w.root        (stage 02)
#          $ZANALYSIS/output/pbpb/rootfile/mc_tt.root       (stage 02)
#          $ZANALYSIS/output/pbpb/rootfile/data_file.root   (stage 03)
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/normalized/FA_<variant>.root
# =============================================================================
stage_05_pbpb_normalize() {
    banner "05 PbPb normalize  [NEW: pbpb/normalize.C (called 1..8)]"
    # Old run_all.C ran plot_normalize(1) ... plot_normalize(8) sequentially.
    for opt in 1 2 3 4 5 6 7 8; do
        run_root "$ZANALYSIS/pbpb" "normalize.C($opt)"
    done
}

# =============================================================================
# STAGE 06 — PbPb templates: BASIS (pass 1 of 2)  [NEW]
# -----------------------------------------------------------------------------
# First template pass. Produces the 4 "basis" template files that:
#   (a) the χ² first pass (stage 10) compares data against to find initial
#       (Δm, Δσ) minima — those minima then seed the zoomin scan ranges
#       written under PP_CHI2_DIR/zoomin/version_X/, and
#   (b) downstream stages also need around (see stage 13).
#
# These four are produced from the bwgaus raw fit files (~/bwgaus/raw_*.root,
# pp_raw_*.root) — they're the only variants whose input does NOT depend on
# the ratio grids (stages 11/12), which is why they have to come first.
#
# Parallel: defaults to JOBS=8 (Apple M4 Pro tuned). Override per-run with
# e.g. `JOBS=1 bash walkthrough.sh 06` (force serial) or `JOBS=12 ...` (max).
#
# INPUTS:  ~/bwgaus/raw_*.root, pp_raw_*.root  (static raw bwgaus fit outputs);
#          PbPb MC + mc_eff.root (from stages 01, 02)
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/version_<v>/template_<variant>.root
#          for the 4 basis variants
# =============================================================================
stage_06_pbpb_templates_basis() {
    banner "06 PbPb templates - basis (pass 1 of 2)  [NEW: pbpb/templates.C]"
    local BASIS_VARIANTS=(
        PbPb            # per-centrality, coarse PbPb (input: ~/bwgaus/raw_*.root)
        pp_bk           # pp with background    (input: ~/bwgaus/pp_raw_bk.root)
        pp_nobk         # pp without background (input: ~/bwgaus/pp_raw_nobk.root)
        pp_mass_range   # pp mass-range syst    (input: ~/bwgaus/pp_raw_mass_range.root)
    )
    _run_templates_parallel "${BASIS_VARIANTS[@]}"
}

# =============================================================================
# STAGE 07 — pp data skim  [NEW]
# -----------------------------------------------------------------------------
# Skims the pp Z→μμ data ntuple and writes per-run-group + per-phi-bin mass
# histograms (plus the phi-flattened versions). Outputs are consumed by the
# pp leg of the fine χ² scan and the systematic-variants chain.
#
# Migrated from ~/pp_18/{skimdata.C, SkimNew.C}. Adds TH1::SetDefaultSumw2()
# (fixes the 26-TH1D sumw2 gap) and drops the unused barrel-only relic.
# (pp_with_iso.C is intentionally NOT used — that workflow is dead.)
#
# INPUTS:  pp data ntuple (~/ROOTFILES/Oniatree_ppData2018D_*.root),
#          mc_eff.root + pT_file.root (from pbpb stages 01, 04),
#          /Users/zhenghuang/pp_18/cos_fit_save/data.root
# OUTPUTS: $ZANALYSIS/output/pp/rootfile/data_file.root;
#          appends pp pT spectra into the shared
#          $ZANALYSIS/output/pbpb/rootfile/pT_file.root
# =============================================================================
stage_07_pp_skim_data() {
    banner "07 pp data skim  [NEW: pp/data_skim.C]"
    run_root "$ZANALYSIS/pp" "data_skim.C"
}

# =============================================================================
# STAGE 08 — pp signal MC  [NEW]
# -----------------------------------------------------------------------------
# Generates the pp signal Z→μμ MC mass histograms: inclusive + per-phi-bin
# (16 bins), each in three flavours — 2D pT-y reweighting (nominal), 1D pT
# reweighting (Nominal_1DpT variant), and no reweighting (sanity reference).
# Feeds the pp template builder used by the ratios + χ² scan.
#
# Migrated from ~/pp_18/{skimmc.C, ppmc.C}. Adds TH1::SetDefaultSumw2()
# (fixes the 11-TH1D sumw2 gap), drops the unused barrel-only / typo'd
# locals, and drops the diagnostic TCanvas + SaveAs block from the original.
#
# Also appends pp MC pT spectra (mc_pp_pT, mc_pp_pT_y) into the shared
# mc_pTratio.root in the pbpb output dir, mirroring how pbpb/backgrounds.C
# writes mc_PbPb_pT{,_y}. Stage 09 reads all four to compute the MC ratios.
#
# INPUTS:  pp MC ntuple (~/ROOTFILES/combined_pp_mc.root),
#          $ZANALYSIS/output/pbpb/rootfile/mc_pTratio.root
#          (FA_ratio_fit + FA_2D_ratio_mc, written by stage 09)
# OUTPUTS: $ZANALYSIS/output/pp/rootfile/mc_signal.root;
#          appends pp MC pT spectra into the shared
#          $ZANALYSIS/output/pbpb/rootfile/mc_pTratio.root
# =============================================================================
stage_08_pp_signal_mc() {
    banner "08 pp signal MC  [NEW: pp/signal_mc.C]"
    run_root "$ZANALYSIS/pp" "signal_mc.C"
}

# =============================================================================
# STAGE 09 — pp pT reweighting (1D and 2D)  [NEW]
# -----------------------------------------------------------------------------
# Computes the pT reweighting that makes MC kinematic shapes match data.
# Both 1D and 2D versions are kept: 2D is the *nominal* reweighting; 1D is
# used as a *systematic* variant (the pp `Nominal_1DpT` variant).
#
# Migrated from ~/pp_18/pTreweight{,_mc,_2D,_2D_mc}.C. Adds defensive
# TH1::SetDefaultSumw2(); drops the diagnostic canvas/SaveAs PDFs and the
# unused iseta branch.
#
# mc_pTratio.root is fully produced inside this repo: stage 02
# (pbpb/backgrounds.C, opt==1) writes mc_PbPb_pT{,_y}, and stage 08
# (pp/signal_mc.C) appends mc_pp_pT{,_y}. No manual seeding from
# ~/ZBoson_18/rootfile/ is needed.
#
# INPUTS:  outputs of stages 02, 04, 07, 08 (pT_file.root + mc_pTratio.root,
#          both in $ZANALYSIS/output/pbpb/rootfile/)
# OUTPUTS: FA_ratio_fit + ratio histos + FA_2D_ratio_{data,mc} appended into
#          pT_file.root and mc_pTratio.root under $ZANALYSIS/output/pbpb/rootfile/
# =============================================================================
stage_09_pp_reweight() {
    banner "09 pp pT reweighting  [NEW: pp/reweight_{1d,1d_mc,2d,2d_mc}.C]"
    run_root "$ZANALYSIS/pp" "reweight_1d.C"     # 1D, data — systematic variant
    run_root "$ZANALYSIS/pp" "reweight_1d_mc.C"  # 1D, MC   — systematic variant
    run_root "$ZANALYSIS/pp" "reweight_2d.C"     # 2D, data — nominal
    run_root "$ZANALYSIS/pp" "reweight_2d_mc.C"  # 2D, MC   — nominal
}

# =============================================================================
# (former diagnostic mass fits — DROPPED)
# -----------------------------------------------------------------------------
# ~/pp_18/fit.C and ~/pp_18/fit_HI.C (RooFit BW⊗CB + exponential-background
# fits) are diagnostic-only — their outputs are not consumed by any later
# stage. Same situation as the PbPb get_fit_mc.C / get_fit.C, which were
# dropped earlier. Both removed during the pp/ migration.
# =============================================================================

# =============================================================================
# STAGE 10 — χ² FIRST pass (seed zoomin scan ranges)  [NEW]
# -----------------------------------------------------------------------------
# Two-pass template / χ² flow:
#
#   06   basis templates (4)                ─┐
#   10   χ² first pass — uses basis only,    │  zoomin .txt seed
#        firsttime=true, writes              │  not yet refined
#        PP_CHI2_DIR/zoomin/version_X/*.txt ─┘
#   11   ratios PbPb (reads .txt, writes ratio grids) ─┐
#   12   ratios pp    (reads .txt, writes ratio grids) │  ratios ready
#   13   PbPb templates zoomin (17) — uses ratios     ─┘  for zoomin
#   14   χ² final pass — uses basis + zoomin,
#        firsttime=false, refined answer
#
# This stage runs run_chi2(/*firsttime=*/1). With no zoomin templates yet
# loaded, the constructor opens them with openOrWarn (warns, returns null),
# the coarse χ² runs from h_mc_signal (basis), and saveChi2Region writes the
# scan-range .txt files that stages 11/12 then consume.
#
# INPUTS:  PbPb basis templates (stage 06): template_PbPb.root, template_pp_*.root
#          PbPb data + normalized backgrounds (stages 03–05)
#          pp data (stage 07)
#          NOTE: zoomin template files are NOT required here — missing-file
#                warnings on PbPb_zoomin_*/pp_zoomin_* are expected on a cold
#                start.
# OUTPUTS: $ZANALYSIS/output/pp/chi2/zoomin/version_<v>/*.txt
#          (plus the usual stage-12 outputs, but the dM/dWidth values from
#           the first pass are not used — they're recomputed in stage 14.)
# =============================================================================
stage_10_chi2_first_pass() {
    banner "10 χ² first pass  [NEW: pp/run_chi2.C(1) — seeds zoomin .txt from basis]"
    run_root "$ZANALYSIS/pp" "run_chi2.C(1)"
}

# =============================================================================
# STAGE 11 — PbPb ratio grid (zoom-in)  [NEW]
# -----------------------------------------------------------------------------
# Generates the densely sampled grid of BW⊗Gauss deformation ratios per
# PbPb centrality / pT bin. Each ratio is a TF1 stored as
# Compare_shift_{i}_smear_{j} inside a per-bin ROOT file.
#
# Reads (Δm, Δσ) search bounds from text files at
# PP_CHI2_DIR/zoomin/version_X/ — produced by stage 10 (and refined by
# stage 14 on subsequent iterations).
#
# INPUTS:  $ZANALYSIS/output/pp/chi2/zoomin/version_<v>/PbPb_FA_*.txt
# OUTPUTS: $ZANALYSIS/output/ratios/zoomin/version_<v>/*.root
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
# INPUTS:  $ZANALYSIS/output/pp/chi2/zoomin/version_<v>/pp_FA_*.txt
# OUTPUTS: $ZANALYSIS/output/ratios/zoomin_pp/version_<v>/*.root
# =============================================================================
stage_12_ratios_pp() {
    banner "12 pp ratio grid  [NEW: ratios/run_pp.C]"
    run_root "$ZANALYSIS/ratios" "run_pp.C"
}

# =============================================================================
# STAGE 13 — PbPb templates: ZOOMIN (pass 2 of 2)  [NEW]
# -----------------------------------------------------------------------------
# Second template pass. Produces the 17 zoomin template files (9 PbPb + 8 pp)
# whose inputs are the refined ratio grids from stages 11/12.
#
# Parallel: defaults to JOBS=8 (Apple M4 Pro tuned). 17 variants in 4 batches
# of 8 (1 warmup + remaining 16 in two waves of 8) — typically ~3-4x faster
# than serial. Override per-run with `JOBS=1` (serial) or `JOBS=12` (max).
#
# INPUTS:  ratio grids from stages 11–12 (per variant);
#          PbPb MC + mc_eff.root (from stages 01, 02)
# OUTPUTS: $ZANALYSIS/output/pbpb/rootfile/version_<v>/template_<variant>.root
#          for the 17 zoomin variants
# =============================================================================
stage_13_pbpb_templates_zoomin() {
    banner "13 PbPb templates - zoomin (pass 2 of 2)  [NEW: pbpb/templates.C]"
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
    _run_templates_parallel "${PBPB_VARIANTS[@]}" "${PP_VARIANTS[@]}"
}

# =============================================================================
# STAGE 14 — χ² FINAL pass using basis + zoomin templates  [NEW]
# -----------------------------------------------------------------------------
# Refined (Δm, Δσ) χ² scan using both the basis templates AND the zoomin
# templates produced in stage 13. firsttime=false so readlimit() loads the
# refined scan ranges from PP_CHI2_DIR/zoomin/version_X/*.txt.
#
# Produces 2D χ² histograms (per PbPb centrality and pp), contour TGraphs,
# best-fit-template records, and per-version dM/dWidth summary TGraphs that
# feed stages 15–17.
#
# KNOWN BUG (FIXED): chisquaretest.h used to crash when a new systematic
# `type` was added because the corresponding zoomin template file is missing —
# Get(...) returned nullptr and was dereferenced. pp/chisquaretest.h now
# presence-checks every TFile::Open / TFile::Get via chi2helpers::openOrWarn
# and chi2helpers::getOrWarn<T>.
#
# INPUTS:  $ZANALYSIS/output/pbpb/rootfile/version_<v>/template_PbPb*.root  (basis + zoomin)
#          $ZANALYSIS/output/pbpb/rootfile/version_<v>/template_pp*.root    (basis + zoomin)
#          $ZANALYSIS/output/pbpb/rootfile/data_file.root
#          $ZANALYSIS/output/pp/rootfile/data_file.root
#          $ZANALYSIS/output/pbpb/rootfile/normalized/FA_<variant>.root
#          $ZANALYSIS/output/pbpb/rootfile/mc_signal.root (vacuum overlay)
#          $ZANALYSIS/output/pp/chi2/zoomin/version_<v>/*.txt
# OUTPUTS: $ZANALYSIS/output/pp/chi2/{pbpb,pp}/version_<v>/{chi2plots,datamc,datadata,contour}/raw/...
#          $ZANALYSIS/output/pp/chi2/contourrootfile/everything.root
#          $ZANALYSIS/output/pp/chi2/bestfittemplaterootfile/template.root
#          $ZANALYSIS/output/pp/chi2/All_plots_version_<v>.root
#          (refines $ZANALYSIS/output/pp/chi2/zoomin/version_<v>/*.txt for the next iteration)
# =============================================================================
stage_14_fine_chi2() {
    banner "14 χ² final pass  [NEW: pp/run_chi2.C — uses basis + zoomin templates]"
    run_root "$ZANALYSIS/pp" "run_chi2.C"
}

# =============================================================================
# STAGE 15 — combine contours  [NEW]
# -----------------------------------------------------------------------------
# Reads stage 14's per-centrality / per-runperiod χ² minima and 1σ / 2σ contour
# TGraphs, fits an ellipse to each, and renders the stat + syst ellipse
# comparison plots. Both PbPb (11 centralities) and pp (inclusive period) sides
# are unified here.
#
# INPUTS:  $ZANALYSIS/output/pp/chi2/contourrootfile/everything.root
#          $ZANALYSIS/output/pp/chi2/bestfittemplaterootfile/template.root
# OUTPUTS: $ZANALYSIS/output/pp/final/contourtest/{,degen/}contour.root
#          $ZANALYSIS/output/pp/final/contourtest/{,degen/}*.png
#          $ZANALYSIS/output/pp/final/combined_contour_tgraphs.root
# =============================================================================
stage_15_contours() {
    banner "15 combine contours  [NEW: pp/combine_contours.C]"
    run_root "$ZANALYSIS/pp" "combine_contours.C"
}

# =============================================================================
# STAGE 16 — systematics  [NEW]
# -----------------------------------------------------------------------------
# Reads stage 14's All_plots_version_<v>.root, builds per-variant systematic
# bands (dM, dWidth) for PbPb, pp, and PbPb−pp, and renders both the per-
# variant overlays and the combined stack canvas. (PbPb and pp have different
# systematic lists — unified at the pp-minus-PbPb diff step.)
#
# INPUTS:  $ZANALYSIS/output/pp/chi2/All_plots_version_<v>.root
# OUTPUTS: $ZANALYSIS/output/pp/final/systematic/{FA,pp_FA}_d{M,W}{,_diff,_diff_stack}.png
#          $ZANALYSIS/output/pp/final/nominal_syst_tgraph.root
# =============================================================================
stage_16_systematics() {
    banner "16 systematics  [NEW: pp/systematics.C]"
    run_root "$ZANALYSIS/pp" "systematics.C"
}

# =============================================================================
# STAGE 17 — final plots + theory overlay  [NEW]
# -----------------------------------------------------------------------------
# Renders the publication-quality result plots (stat markers + syst boxes) and
# overlays theory predictions from PP_THEORY_TXT.
#
# INPUTS:  $ZANALYSIS/output/pp/final/contourtest/degen/contour.root
#          $PP_THEORY_TXT (currently ~/pp_18/dM-dsigma.txt)
# OUTPUTS: $ZANALYSIS/output/pp/final/send_to_frank.root
#          $ZANALYSIS/output/pp/final/final_plot_with_theory/d{M,W}_with_theory.pdf
# =============================================================================
stage_17_final_plots() {
    banner "17 final plots  [NEW: pp/final_plots.C]"
    run_root "$ZANALYSIS/pp" "final_plots.C"
}

# =============================================================================
# Dispatch
# =============================================================================
ALL_STAGES=(
    stage_01_pbpb_efficiency
    stage_02_pbpb_backgrounds
    stage_03_pbpb_data                 # was 04 — must precede normalize
    stage_04_pbpb_ssbkg                # was 05 — must precede normalize
    stage_05_pbpb_normalize            # was 03 — depends on 02 + 03 + 04
    stage_06_pbpb_templates_basis      # PASS 1: basis (4 variants)
    stage_07_pp_skim_data
    stage_08_pp_signal_mc
    stage_09_pp_reweight
    stage_10_chi2_first_pass           # χ² firsttime=1 → seeds zoomin .txt
    stage_11_ratios_pbpb
    stage_12_ratios_pp
    stage_13_pbpb_templates_zoomin     # PASS 2: zoomin (17 variants)
    stage_14_fine_chi2                 # χ² firsttime=0 → final answer
    stage_15_contours
    stage_16_systematics
    stage_17_final_plots
)

list_stages() {
    echo "Zanalysis pipeline — stages (run order):"
    echo
    for s in "${ALL_STAGES[@]}"; do
        local num="${s#stage_}"; num="${num%%_*}"
        local name="${s#stage_${num}_}"
        printf "  %s  %-28s  %s\n" "$num" "$name" "$(short_marker "$s")"
    done
    echo
    echo "Run one:        bash walkthrough.sh <number-or-name>"
    echo "Run all:        bash walkthrough.sh --all"
    echo "Two-pass pT:    bash walkthrough.sh --converge   (stages 01-09 then re-run 07-09)"
    echo
    echo "Parallel:       template stages 06 and 13 default to JOBS=8 (Apple M4 Pro tuned)."
    echo "                Override per-run, e.g. JOBS=1 to force serial or JOBS=12 to push harder."
}

# Run stages whose number falls within [from, to] inclusive.
run_stage_range() {
    local from="$1" to="$2"
    for s in "${ALL_STAGES[@]}"; do
        local num="${s#stage_}"; num="${num%%_*}"
        num=$((10#$num))  # strip leading zero; force base-10
        if (( num >= from && num <= to )); then
            "$s"
        fi
    done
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
    if [[ "$1" == "--converge" ]]; then
        banner "PASS 1: stages 01-09 — stages 07/08 use weight = 1 (fallback)"
        run_stage_range 1 9
        banner "PASS 2: re-run stages 07-09 with the real pT weights now in place"
        run_stage_range 7 9
        return
    fi
    run_one "$1"
}

main "$@"

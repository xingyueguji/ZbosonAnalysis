// =============================================================================
// pp/paths.h — absolute paths used by every pp production stage.
// =============================================================================
// Single place to update if this repo moves to a different machine or user
// home. Each pp stage should include this header and refer to the constants
// instead of writing path literals inline.
//
// Mirrors pbpb/paths.h. The two output trees deliberately use the same
// $ZANALYSIS/output/{pbpb,pp}/rootfile/ layout, and the shared pT_file.root
// (which both legs append to) lives under the pbpb output dir — see
// PP_PBPB_OUTPUT_DIR below.
// =============================================================================
#pragma once

#include "TString.h"

// Where pp stages write their .root outputs. Created (recursive mkdir) on
// first use by whichever stage runs first.
const TString PP_OUTPUT_DIR =
    "/Users/zhenghuang/Zanalysis/output/pp/rootfile/";

// pbpb-side outputs that pp stages read:
//   - mc_eff.root          (efficiency tables, written by pbpb/efficiency.C)
//   - pT_file.root         (shared pT reweighting file; pp appends pp-side
//                           pT_spec_pp_FA + pT_y_spec_pp_FA in UPDATE mode)
const TString PP_PBPB_OUTPUT_DIR =
    "/Users/zhenghuang/Zanalysis/output/pbpb/rootfile/";

// Cosine-modulation fit file used to phi-flatten the data mass peak.
// Still served from the (untouched) ~/pp_18/ folder; will move once the
// stage that produces it migrates into this repo.
const TString PP_COS_FIT_DIR =
    "/Users/zhenghuang/pp_18/cos_fit_save/";

// Where the χ² scan (stage 12) writes/reads its zoom-in scan-range text
// files (produced by saveChi2Region, consumed by readlimit / readlimitpp
// on subsequent iterations) and its diagnostic plots/ROOT outputs.
const TString PP_CHI2_DIR =
    "/Users/zhenghuang/Zanalysis/output/pp/chi2/";

// Where stages 13/14/15 (contour combination, systematic bands, final
// publication plots + theory overlay) write their outputs. Reads come
// from PP_CHI2_DIR + paths under PP_FINAL_DIR itself.
const TString PP_FINAL_DIR =
    "/Users/zhenghuang/Zanalysis/output/pp/final/";

// Theory-prediction text file (consumed by stage 15 add_theory). Still
// served from ~/pp_18/ until either migrated or replaced by a newer file.
const TString PP_THEORY_TXT =
    "/Users/zhenghuang/pp_18/dM-dsigma.txt";

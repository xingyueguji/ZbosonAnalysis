// =============================================================================
// pbpb/paths.h — absolute paths used by every pbpb production stage.
// =============================================================================
// Keeping every hardcoded path in one place so a future move (different
// machine, different user home) is a single edit. Each stage should include
// this header and refer to these constants instead of writing path literals
// inline.
// =============================================================================
#pragma once

#include "TString.h"

// Input weight / efficiency tables shipped alongside this repo.
const TString PBPB_WEIGHTS_DIR =
    "/Users/zhenghuang/Zanalysis/pbpb/WeightsAndEfficiencies_Z2mummu/";

// ROOT dictionary for the custom UCharVecVec branch type used by the
// VertexComposite TTrees. Loaded by every stage that opens the ntuples.
const TString PBPB_HEADER_DIR =
    "/Users/zhenghuang/Zanalysis/pbpb/header/";

// Where stages write their .root outputs. Created (recursive mkdir) on first
// use by whichever stage runs first.
const TString PBPB_OUTPUT_DIR =
    "/Users/zhenghuang/Zanalysis/output/pbpb/rootfile/";

// Where pbpb stages write their diagnostic plots (PDF / PNG). Each stage
// builds its own sub-tree underneath (e.g. composite/<variant>/composite_<i>.pdf
// for normalize.C). The directory is auto-created on first SaveAs.
const TString PBPB_PLOTS_DIR =
    "/Users/zhenghuang/Zanalysis/output/pbpb/plots/";

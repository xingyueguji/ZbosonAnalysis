// =============================================================================
// run_pbpb
// =============================================================================
// Renamed from ~/bwgaus/run_ratio_zoomed_in.C.
// Function renamed run_ratio_zoomed_in -> run_pbpb.
//
// Loops over the 9 PbPb systematic variants x 11 centrality bins, reads the
// per-bin (Delta-m, Delta-sigma) search bounds from pp_18/zoomin/version_X/
// text files, and writes a 42x42 ratio grid per bin into the output dir.
//
// Path changes vs. the original:
//   - Input bounds dir is now an absolute path into ~/pp_18/zoomin/version_X
//     (the migration leaves the old folder untouched).
//   - Output dir is an absolute path under Zanalysis/output/ratios/zoomin
//     so writes are CWD-independent and stay inside the new repo.
//   - The output directory is created if missing (gSystem->mkdir).
//
// The duplicated `extractRangesAndCallFunction` helper was lifted into
// make_ratio.C as `read_bounds(...)`. This file just calls it.
//
// The 9-element `variation` list matches the historical bwgaus names
// (lowercase, with underscores). They map to the canonical PbPb systematic
// list in config/pipeline.conf as follows:
//
//     bwgaus name        pipeline.conf SYSTEMATICS_PBPB
//     --------------------------------------------------------
//     nominal            Nominal
//     tnpU               tnpU
//     tnpD               tnpD
//     acoup              Acoup
//     acodown            Acodown
//     nominal_no_bk_sub  nominal_nobk
//     nominal_range      massrange
//     HF_up              HFup
//     HF_down            HFdown
//
// The case/spelling drift will be unified during the pp/ migration; for now
// the bwgaus-side names are preserved so the .txt filename lookups in
// pp_18/zoomin/version_X/ still match.
// =============================================================================

#include "make_ratio.C"

#include <TSystem.h>
#include <TString.h>

void run_pbpb(int version = 2)
{
    // The canonical 11-element bin index (mixed centrality % and pT GeV).
    // See common/plotting_helper.h for the meaning of each `cent` slot.
    Double_t centlowlimit[11]  = {0, 10, 20, 30, 0,   0,   6.5, 14.5, 26.5, 0,  15};
    Double_t centhighlimit[11] = {10, 20, 30, 100, 100, 6.5, 14.5, 26.5, 100, 15, 100};

    TString prefix;
    TString readfile;
    if (version == 0) {
        prefix   = TString("/Users/zhenghuang/Zanalysis/output/ratios/zoomin/version_0/");
        readfile = TString("/Users/zhenghuang/pp_18/zoomin/version_0/");
    }
    else if (version == 1) {
        prefix   = TString("/Users/zhenghuang/Zanalysis/output/ratios/zoomin/version_1/");
        readfile = TString("/Users/zhenghuang/pp_18/zoomin/version_1/");
    }
    else {
        prefix   = TString("/Users/zhenghuang/Zanalysis/output/ratios/zoomin/version_2/");
        readfile = TString("/Users/zhenghuang/pp_18/zoomin/version_2/");
    }

    gSystem->mkdir(prefix, kTRUE);

    const TString variation[9] = {
        "nominal", "tnpU", "tnpD", "acoup", "acodown",
        "nominal_no_bk_sub", "nominal_range", "HF_up", "HF_down"
    };

    const TString type = "FA_";

    for (int var = 0; var < 9; var++) {
        for (int cent = 0; cent < 11; cent++) {
            TString filename = readfile
                + TString("PbPb_") + type + variation[var] + "_"
                + Form("%.1f-%.1f.txt", centlowlimit[cent], centhighlimit[cent]);
            TString savedname = prefix
                + TString("PbPb_") + type + variation[var] + "_"
                + Form("%.1f_%.1f.root", centlowlimit[cent], centhighlimit[cent]);
            read_bounds(std::string(filename.Data()), std::string(savedname.Data()));
        }
    }
    std::cout << "Finished" << std::endl;
}

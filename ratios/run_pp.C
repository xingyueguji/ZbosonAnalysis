// =============================================================================
// run_pp
// =============================================================================
// Renamed from ~/bwgaus/run_ratio_zoomed_in_pp.C.
// Function renamed run_ratio_zoomed_in_pp -> run_pp.
//
// Loops over the 8 pp systematic variants (single inclusive sample, no
// centrality split), reads (Delta-m, Delta-sigma) search bounds from stage
// 12's zoomin output (PP_CHI2_DIR + "zoomin/version_X/"), and writes a 42x42
// ratio grid per variant into the output dir.
//
// Same path-handling and helper-extraction as run_pbpb.C (see that file's
// header for the rationale on reading from PP_CHI2_DIR).
//
// The 8-element `variation` list matches the historical bwgaus names and
// maps to the canonical pp systematic list in config/pipeline.conf as:
//
//     bwgaus name        pipeline.conf SYSTEMATICS_PP
//     --------------------------------------------------------
//     nominal            Nominal
//     tnpU               TnPU
//     tnpD               TnpD
//     acoup              Acoup
//     acodown            Acodown
//     nominal_no_bk_sub  Nominal_nobk
//     nominal_range      Nominal_mass_range
//     1D_pT              Nominal_1DpT
//
// The case/spelling drift will be unified during the pp/ migration.
// =============================================================================

#include "make_ratio.C"
#include "../pp/paths.h"

#include <TSystem.h>
#include <TString.h>

void run_pp(int version = 2)
{
    const TString variation[8] = {
        "nominal", "tnpU", "tnpD", "acoup", "acodown",
        "nominal_no_bk_sub", "nominal_range", "1D_pT"
    };

    const TString version_dir = Form("version_%d/", version);
    const TString prefix   = TString("/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/") + version_dir;
    const TString readfile = PP_CHI2_DIR + "zoomin/" + version_dir;

    gSystem->mkdir(prefix, kTRUE);

    const TString type = "FA_";

    for (int var = 0; var < 8; var++) {
        TString filename  = readfile + TString("pp_") + type + variation[var] + "_22.txt";
        TString savedname = prefix   + TString("pp_") + type + variation[var] + "_22.root";
        read_bounds(std::string(filename.Data()), std::string(savedname.Data()));
    }
    std::cout << "Finished" << std::endl;
}

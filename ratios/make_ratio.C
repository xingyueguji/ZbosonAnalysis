// =============================================================================
// make_ratio
// =============================================================================
// Renamed from ~/bwgaus/createratio.C. Function renamed createratio -> make_ratio.
//
// Builds a 42x42 grid of (Delta-m, Delta-sigma) deformation ratios for the
// Z mass peak, each ratio being (shifted BW) / (nominal BW) evaluated as
// a TF1 and written into `filename` under the key Compare_shift_{i}_smear_{j}.
//
// Also defines `read_bounds(...)`, a helper that reads (Delta-m, Delta-sigma)
// search bounds from one of the text files written by the pp_18 coarse scan
// and calls make_ratio with them. Previously this helper was duplicated in
// both run_ratio_zoomed_in.C and run_ratio_zoomed_in_pp.C — now it lives
// here so the two runners can share it.
// =============================================================================

#include "bwgauss.h"

#include <TSystem.h>

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

void make_ratio(TString filename       = "0-10_theory.root",
                double  shiftlowbin    = -0.06287,
                double  shifthighbin   = -0.06287,
                double  smearlowbin    =  0.08064,
                double  smearhighbin   =  0.08064)
{
    // ZInvMassTheory (per centrality 0-10, 10-20, ..., 60-70):
    //   {-0.06287, -0.1768, -0.2451, -0.3271, -0.3362, -0.3294, -0.2702}
    // ZWidthTheory:
    //   { 0.08064,  0.2219,  0.3062,  0.4018,  0.4246,  0.4155,  0.354 }

    const int nbins_mass_shift = 42;
    const int nbins_smear      = 42;

    double shift_bin[nbins_mass_shift];
    double smear_bin[nbins_smear];

    double shiftamount    = (shifthighbin - shiftlowbin) / (nbins_mass_shift - 1);
    double smearedamount  = (smearhighbin - smearlowbin) / (nbins_smear - 1);

    std::cout << "Shift amount is " << shiftamount
              << " Smear amount is " << smearedamount << std::endl;

    for (int i = 0; i < nbins_mass_shift; i++) {
        shift_bin[i] = shiftlowbin + i * shiftamount;
        if (std::fabs(shift_bin[i]) < 1e-10) shift_bin[i] = 0.0;
    }
    for (int j = 0; j < nbins_smear; j++) {
        smear_bin[j] = smearlowbin + j * smearedamount;
        if (std::fabs(smear_bin[j]) < 1e-10) smear_bin[j] = 0.0;
    }

    TNamed *namedString = new TNamed(
        "Description",
        Form("This is shift %.5f_%.5f smear %.5f_%.5f",
             shiftlowbin, shifthighbin, smearlowbin, smearhighbin));

    for (int i = 0; i < nbins_mass_shift; i++) {
        for (int j = 0; j < nbins_smear; j++) {
            bwgauss *o1 = new bwgauss(91.1876, 2.4955,
                                      91.1876 + shift_bin[i],
                                      2.4955  + smear_bin[j]);
            o1->plotPdf(o1->bw, o1->bw2, o1->x, namedString,
                        Form("Compare_shift_%i_smear_%i", i, j), filename);
        }
    }
}

// Read (Delta-m, Delta-sigma) search bounds from `bounds_file` and feed them
// into make_ratio, writing the grid out to `out_root`.
//
// The bounds file is produced by pp_18's coarse scan. Format:
//   X-axis Range: [xmin, xmax]
//   Y-axis Range: [ymin, ymax]
void read_bounds(const std::string &bounds_file, const std::string &out_root)
{
    std::ifstream file(bounds_file);
    if (!file) {
        std::cerr << "Error: Unable to open file " << bounds_file << std::endl;
        return;
    }

    std::vector<double> ranges(4);   // xmin, xmax, ymin, ymax
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream iss(line);
        std::string key;
        if (line.find("X-axis Range:") != std::string::npos) {
            char ch;
            iss >> key >> key >> ch >> ranges[0] >> ch >> ranges[1];
        }
        else if (line.find("Y-axis Range:") != std::string::npos) {
            char ch;
            iss >> key >> key >> ch >> ranges[2] >> ch >> ranges[3];
        }
    }
    file.close();

    std::cout << "Extracted ranges: ["
              << ranges[0] << ", " << ranges[1] << ", "
              << ranges[2] << ", " << ranges[3] << "]" << std::endl;

    make_ratio(out_root.c_str(), ranges[0], ranges[1], ranges[2], ranges[3]);
}

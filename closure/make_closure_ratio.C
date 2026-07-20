// =============================================================================
// make_closure_ratio — STANDALONE CLOSURE STUDY (not part of the pipeline)
// =============================================================================
// Builds the (Delta-m, Delta-sigma) BW-deformation ratio grid for the closure
// tests, centered on (0,0). Same construction as ratios/make_ratio.C — each
// grid point is (shifted BW)/(nominal BW) as a TF1, key
// Compare_shift_{i}_smear_{j} — but with the closure-specific grid:
//
//   41 x 41 points, shift and smear both in [-0.100, +0.100] GeV
//   -> step = 0.200/40 = exactly 5 MeV, and (0,0) is grid point (20,20),
//      so perfect closure lands on a bin center.
//
// (The pipeline's basis/zoomin grids are 42-point and centered on the
// measured best fit — none of them covers a symmetric window around 0.)
//
// Output: output/closure/ratio_zero_centered.root
// Run:    cd closure && root -b -q -l 'make_closure_ratio.C+'
// =============================================================================

#include "../ratios/bwgauss.h"
#include "paths.h"

#include <TSystem.h>
#include <TNamed.h>
#include <TString.h>

#include <cmath>
#include <iostream>

void make_closure_ratio()
{
    const int    nbins_mass_shift = 41;
    const int    nbins_smear      = 41;
    const double shiftlowbin  = -0.100, shifthighbin = 0.100;
    const double smearlowbin  = -0.100, smearhighbin = 0.100;

    const TString out_path = CLOSURE_OUTPUT_DIR + "ratio_zero_centered.root";
    gSystem->mkdir(CLOSURE_OUTPUT_DIR, kTRUE);
    // bwgauss::plotPdf opens the file in UPDATE mode; remove any stale grid
    // first so a re-run (e.g. after a grid change) can't mix old and new keys.
    gSystem->Unlink(out_path);

    double shift_bin[nbins_mass_shift];
    double smear_bin[nbins_smear];

    const double shiftamount   = (shifthighbin - shiftlowbin) / (nbins_mass_shift - 1);
    const double smearedamount = (smearhighbin - smearlowbin) / (nbins_smear - 1);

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
        Form("This is shift %.5f_%.5f smear %.5f_%.5f (closure grid, 41x41)",
             shiftlowbin, shifthighbin, smearlowbin, smearhighbin));

    for (int i = 0; i < nbins_mass_shift; i++) {
        for (int j = 0; j < nbins_smear; j++) {
            bwgauss *o1 = new bwgauss(91.1876, 2.4955,
                                      91.1876 + shift_bin[i],
                                      2.4955  + smear_bin[j]);
            o1->plotPdf(o1->bw, o1->bw2, o1->x, namedString,
                        Form("Compare_shift_%i_smear_%i", i, j), out_path);
        }
        std::cout << "shift row " << i << " / " << nbins_mass_shift - 1 << "\r" << std::flush;
    }
    std::cout << std::endl << "Wrote " << out_path << std::endl;
}

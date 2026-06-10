// =============================================================================
// reweight_1d  (was ~/pp_18/pTreweight.C)
// =============================================================================
// Walkthrough stage 09 (1D, data). Reads the per-Z-pT spectra written by
// the data-skim stages (pT_spec_FA from pbpb/data_skim.C, pT_spec_pp_FA
// from pp/data_skim.C), area-normalizes both, computes PbPb / pp as a 1D
// ratio, fits it with a power-law A / (pT + B)^n, and writes both the
// ratio histogram and the fit function (`FA_ratio_fit`) back into
// pT_file.root.
//
// `FA_ratio_fit` is what stage 08 (pp/signal_mc.C) reads for the
// Nominal_1DpT systematic variant of the pp MC.
//
// Migrated from ~/pp_18/pTreweight.C. Changes:
//   - TH1::SetDefaultSumw2() added (defensive — no weighted Fill today, but
//     no cost to have it on; see pp/TODO_sumw2.md).
//   - The drawandsave helper is gone — its visual layout (canvas, pads,
//     TLegend, TLatex, SaveAs) was diagnostic only; the load-bearing piece
//     (the Fit() call) is kept inline. pbpb stages don't write diagnostic
//     PDFs, this matches that convention.
//   - The `iseta` parameter is dropped — analysis is FA-only.
//   - Input filename was `pt_File.root` in the original (case mismatch
//     against `pT_file.root` written by SkimNew.C; macOS HFS+ is
//     case-insensitive so both resolved to the same file). The canonical
//     name here is `pT_file.root`.
//   - Path now goes through pp/paths.h:
//        * read+write pT_file.root in $ZANALYSIS/output/pbpb/rootfile/
// =============================================================================

#include "../common/plotting_helper.h"
#include "paths.h"

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"

#include <cmath>
#include <iostream>

void reweight_1d()
{
   TH1::SetDefaultSumw2();

   plotting_helper *ovo = new plotting_helper();

   TFile *f1 = new TFile(PP_PBPB_OUTPUT_DIR + "pT_file.root", "UPDATE");

   TH1D *PbPb_FA = (TH1D *)f1->Get("pT_spec_FA");
   TH1D *pp_FA   = (TH1D *)f1->Get("pT_spec_pp_FA");
   if (!PbPb_FA || !pp_FA) {
      std::cout << "ERROR: pT_spec_FA / pT_spec_pp_FA missing from "
                << f1->GetName() << " — run pbpb/data_skim.C and pp/data_skim.C first." << std::endl;
      return;
   }

   PbPb_FA->Rebin(4);
   pp_FA  ->Rebin(4);

   ovo->areanormalize(PbPb_FA);
   ovo->areanormalize(pp_FA);

   TH1D *weight_FA = new TH1D("weight_FA", "", 50, 0, 200);
   for (int i = 1; i <= PbPb_FA->GetNbinsX(); i++) {
      double PbPb_val = PbPb_FA->GetBinContent(i);
      double pp_val   = pp_FA  ->GetBinContent(i);
      double PbPb_err = PbPb_FA->GetBinError(i);
      double pp_err   = pp_FA  ->GetBinError(i);

      if (pp_val > 0 && PbPb_val > 0) {
         double ratio     = PbPb_val / pp_val;
         double ratio_err = ratio * std::sqrt(std::pow(PbPb_err / PbPb_val, 2)
                                            + std::pow(pp_err / pp_val, 2));
         weight_FA->SetBinContent(i, ratio);
         weight_FA->SetBinError  (i, ratio_err);
      } else {
         weight_FA->SetBinContent(i, 0);
         weight_FA->SetBinError  (i, 0);
      }
   }

   // Power-law fit: A / (pT + B)^n.
   TF1 *fitFunc = new TF1("fitFunc", "[0]/(x + [1])^[2]", 0, 200);
   fitFunc->SetParameters(3.2, 14.0, 0.3);
   weight_FA->Fit(fitFunc, "R");

   f1->cd();
   weight_FA->Write("",              2);
   fitFunc  ->Write("FA_ratio_fit",  2);
   f1->Close();

   std::cout << "pp/reweight_1d: 1D pT ratio + fit written to pT_file.root" << std::endl;
}

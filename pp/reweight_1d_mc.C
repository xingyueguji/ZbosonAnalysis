// =============================================================================
// reweight_1d_mc  (was ~/pp_18/pTreweight_mc.C)
// =============================================================================
// Walkthrough stage 09 (1D, MC). Same shape as pp/reweight_1d.C but
// operates on the MC pT spectra (mc_PbPb_pT, mc_pp_pT) stored in
// mc_pTratio.root. Computes the PbPb / pp MC ratio, fits a power-law
// A / (pT + B)^n with B clamped to [5.0, 6.0], and writes the fit back as
// `FA_ratio_fit` inside mc_pTratio.root.
//
// `FA_ratio_fit` here is read by stage 08 (pp/signal_mc.C) for the 1D MC
// reweighting.
//
// The two input histograms are produced upstream in this same repo:
//   - `mc_PbPb_pT` — written by pbpb/backgrounds.C (stage 02, opt==1)
//   - `mc_pp_pT`   — written by pp/signal_mc.C   (stage 08)
// Both land in `mc_pTratio.root` under PP_PBPB_OUTPUT_DIR, so this stage
// can run end-to-end after stages 02 and 08.
//
// Migrated changes:
//   - TH1::SetDefaultSumw2() added (defensive).
//   - Diagnostic draw/SaveAs block dropped; Fit() preserved.
//   - Path now goes through pp/paths.h:
//        * read+write mc_pTratio.root in $ZANALYSIS/output/pbpb/rootfile/
// =============================================================================

#include "../common/plotting_helper.h"
#include "paths.h"

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"

#include <cmath>
#include <iostream>

void reweight_1d_mc()
{
   TH1::SetDefaultSumw2();

   plotting_helper *ovo = new plotting_helper();

   TFile *f1 = new TFile(PP_PBPB_OUTPUT_DIR + "mc_pTratio.root", "UPDATE");

   TH1D *PbPb_FA = (TH1D *)f1->Get("mc_PbPb_pT");
   TH1D *pp_FA   = (TH1D *)f1->Get("mc_pp_pT");
   if (!PbPb_FA || !pp_FA) {
      std::cout << "ERROR: mc_PbPb_pT / mc_pp_pT missing from "
                << f1->GetName()
                << " — run pbpb/backgrounds.C (stage 02) and "
                   "pp/signal_mc.C (stage 08) first." << std::endl;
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

   // Power-law fit: A / (pT + B)^n, with B clamped to [5, 6] for MC (matches
   // the original; without the limit the MC fit was unstable in early bins).
   TF1 *fitFunc = new TF1("fitFunc", "[0]/(x + [1])^[2]", 0, 200);
   fitFunc->SetParLimits(1, 5.0, 6.0);
   fitFunc->SetParameters(1.4, 5.1, 0.1);
   weight_FA->Fit(fitFunc, "R");

   f1->cd();
   weight_FA->Write("",             2);
   fitFunc  ->Write("FA_ratio_fit", 2);
   f1->Close();

   std::cout << "pp/reweight_1d_mc: 1D MC pT ratio + fit written to mc_pTratio.root" << std::endl;
}

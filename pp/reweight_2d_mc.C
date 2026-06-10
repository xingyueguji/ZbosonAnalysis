// =============================================================================
// reweight_2d_mc  (was ~/pp_18/pTreweight_2D_mc.C)
// =============================================================================
// Walkthrough stage 09 (2D, MC). Same shape as pp/reweight_2d.C but
// operates on the MC 2D spectra (mc_PbPb_pT_y, mc_pp_pT_y) stored in
// mc_pTratio.root. Writes `FA_2D_ratio_mc` back into the same file.
//
// `FA_2D_ratio_mc` is the *nominal* 2D pT-y reweighting applied to MC in
// pp/signal_mc.C.
//
// The two input histograms are produced upstream in this same repo:
//   - `mc_PbPb_pT_y` — written by pbpb/backgrounds.C (stage 02, opt==1)
//   - `mc_pp_pT_y`   — written by pp/signal_mc.C   (stage 08)
//
// Migrated changes:
//   - TH1::SetDefaultSumw2() added (defensive).
//   - Diagnostic canvas + SaveAs dropped.
//   - Path now goes through pp/paths.h:
//        * read+write mc_pTratio.root in $ZANALYSIS/output/pbpb/rootfile/
// =============================================================================

#include "../common/plotting_helper.h"
#include "paths.h"

#include "TFile.h"
#include "TH2D.h"

#include <iostream>

void reweight_2d_mc()
{
   TH1::SetDefaultSumw2();

   plotting_helper *ovo = new plotting_helper();

   TFile *f1 = new TFile(PP_PBPB_OUTPUT_DIR + "mc_pTratio.root", "UPDATE");

   TH2D *PbPb_FA = (TH2D *)f1->Get("mc_PbPb_pT_y");
   TH2D *pp_FA   = (TH2D *)f1->Get("mc_pp_pT_y");
   if (!PbPb_FA || !pp_FA) {
      std::cout << "ERROR: mc_PbPb_pT_y / mc_pp_pT_y missing from "
                << f1->GetName()
                << " — run pbpb/backgrounds.C (stage 02) and "
                   "pp/signal_mc.C (stage 08) first." << std::endl;
      return;
   }

   ovo->areanormalize(PbPb_FA);
   ovo->areanormalize(pp_FA);

   TH2D *ratio_FA = (TH2D *)PbPb_FA->Clone("ratio_FA");
   ratio_FA->SetTitle("PbPb / pp Ratio (mc)");
   ratio_FA->Divide(pp_FA);
   ratio_FA->SetStats(false);
   ratio_FA->GetXaxis()->SetTitle("y");
   ratio_FA->GetYaxis()->SetTitle("p_{T} [GeV]");

   f1->cd();
   ratio_FA->Write("FA_2D_ratio_mc", 2);
   f1->Close();

   std::cout << "pp/reweight_2d_mc: 2D pT-y MC ratio written to mc_pTratio.root" << std::endl;
}

// =============================================================================
// reweight_2d  (was ~/pp_18/pTreweight_2D.C)
// =============================================================================
// Walkthrough stage 09 (2D, data). Reads the (rapidity × pT) 2D spectra
// written by the data-skim stages (pT_y_spec_FA from pbpb/data_skim.C,
// pT_y_spec_pp_FA from pp/data_skim.C), area-normalizes each, divides PbPb
// by pp, and writes the 2D ratio histogram as `FA_2D_ratio_data` back into
// pT_file.root.
//
// `FA_2D_ratio_data` is the *nominal* 2D pT-y reweighting applied to data
// in pp/data_skim.C.
//
// Migrated changes:
//   - TH1::SetDefaultSumw2() added (defensive; this stage doesn't create
//     any TH that gets weighted Fill, only Clone + Divide).
//   - Diagnostic canvas + SaveAs(./pTratio/2D_ratio_plot_FA_data.pdf) dropped.
//   - Path now goes through pp/paths.h:
//        * read+write pT_file.root in $ZANALYSIS/output/pbpb/rootfile/
// =============================================================================

#include "../common/plotting_helper.h"
#include "paths.h"

#include "TFile.h"
#include "TH2D.h"

#include <iostream>

void reweight_2d()
{
   TH1::SetDefaultSumw2();

   plotting_helper *ovo = new plotting_helper();

   TFile *f1 = new TFile(PP_PBPB_OUTPUT_DIR + "pT_file.root", "UPDATE");

   TH2D *PbPb_FA = (TH2D *)f1->Get("pT_y_spec_FA");
   TH2D *pp_FA   = (TH2D *)f1->Get("pT_y_spec_pp_FA");
   if (!PbPb_FA || !pp_FA) {
      std::cout << "ERROR: pT_y_spec_FA / pT_y_spec_pp_FA missing from "
                << f1->GetName() << " — run pbpb/data_skim.C and pp/data_skim.C first." << std::endl;
      return;
   }

   ovo->areanormalize(PbPb_FA);
   ovo->areanormalize(pp_FA);

   TH2D *ratio_FA = (TH2D *)PbPb_FA->Clone("ratio_FA");
   ratio_FA->SetTitle("PbPb / pp Ratio");
   ratio_FA->GetXaxis()->SetTitle("y");
   ratio_FA->GetYaxis()->SetTitle("p_{T} [GeV]");
   ratio_FA->Divide(pp_FA);
   ratio_FA->SetStats(false);

   f1->cd();
   ratio_FA->Write("FA_2D_ratio_data", 2);
   f1->Close();

   std::cout << "pp/reweight_2d: 2D pT-y data ratio written to pT_file.root" << std::endl;
}

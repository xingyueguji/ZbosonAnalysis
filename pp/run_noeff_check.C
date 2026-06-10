// =============================================================================
// run_noeff_check  —  STANDALONE CROSS-CHECK (not part of the pipeline)
// =============================================================================
// Goal
// ----
// Show that dropping the per-muon efficiency correction does NOT meaningfully
// shift the extracted Z mass / width in the 0-100% centrality bin — i.e. the
// no-efficiency result is consistent with the nominal (efficiency-corrected)
// one. Any difference here is carried by the efficiency correction ALONE,
// because everything else (2D pT-reweight ratio, event weights, background
// subtraction, kinematic cuts, the χ² engine, the coarse grid) is identical.
//
// What it does
// ------------
//   1. Repackages two already-produced 0-100% data mass spectra into the key
//      the χ² engine reads (FA_nominal_4):
//        - eff   : data_file.root  ->  FA_nominal_4                  (1/eff weighted)
//        - noeff : data_file.root  ->  FA_nominal_inclusive_without_eff (weight 1)
//      Both go into cent-4-only files, so the engine processes ONLY cent 4
//      (every other centrality is skipped via its null-data guard).
//   2. Runs the SAME χ² engine (chisquaretest, type=1, version=2, firsttime=1
//      → coarse basis grid, no zoom-in) on each (template, data) pair:
//        - eff   : template_PbPb_eff_check.root   + eff data
//        - noeff : template_PbPb_noeff_check.root + noeff data
//      using the nominal background (FA_nominal.root) for both, per request.
//   3. Reads the coarse χ² minimum of h_chisquare[4] directly (the same min
//      that plottingandformatting would extract as dMass_HI[0]/dWidth_HI[0]),
//      so NO production output under PP_CHI2_DIR is written or clobbered.
//   4. Prints eff vs noeff (Δm, Δσ) and their difference.
//
// Prereq: run pbpb/build_noeff_template.C first (produces the two template
//         files in <PbPb out>/version_2/).
//
// Run:  cd pp && root -b -q -l 'run_noeff_check.C'
// =============================================================================

#include "chisquaretest.h"

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TStyle.h"

#include <iostream>
#include <iomanip>

// Clone histogram `src_key` from `in_path` and write it as FA_nominal_4 into a
// fresh cent-4-only data file at `out_path`. Returns false on failure.
static bool make_cent4_data(const TString &in_path, const TString &src_key,
                            const TString &out_path)
{
   TFile *fin = TFile::Open(in_path, "READ");
   if (!fin || fin->IsZombie()) {
      std::cerr << "ERROR: cannot open " << in_path << std::endl;
      return false;
   }
   TH1D *h = (TH1D *)fin->Get(src_key);
   if (!h) {
      std::cerr << "ERROR: key '" << src_key << "' not in " << in_path << std::endl;
      fin->Close();
      return false;
   }
   TH1D *h_out = (TH1D *)h->Clone("FA_nominal_4");
   h_out->SetDirectory(0);
   fin->Close();

   TFile *fout = new TFile(out_path, "RECREATE");
   fout->cd();
   h_out->Write();
   fout->Close();
   std::cout << "  wrote " << out_path << "  (FA_nominal_4 <- " << src_key << ")" << std::endl;
   return true;
}

// Run the coarse χ² engine for cent bin 4 and read off the minimum (Δm, Δσ).
// Mirrors run_chi2.C's newchisquaretest setup, but stops after the coarse
// pass and extracts the minimum bin the same way plottingandformatting does.
static bool coarse_fit_cent4(const TString &mcfile, const TString &datafile,
                             const TString &bkfile, double &dMass, double &dWidth)
{
   // A deliberately nonexistent zoom-in path → mcfile_zoomin == nullptr, so the
   // coarse-only path is taken (getOrWarn returns null, no crash).
   const TString no_zoomin = PP_CHI2_DIR + "no_such_zoomin_file_for_noeff_check.root";

   chisquaretest *ovo =
      new chisquaretest(mcfile, datafile, bkfile, /*type=*/1, no_zoomin,
                        /*version=*/2, /*useless=*/1, /*firsttime=*/true);
   ovo->RebinAll(1);
   ovo->calculatechisq(/*isbk=*/true, /*iszoomin=*/0);

   TH2D *h = ovo->h_chisquare[4];
   if (!h) {
      std::cerr << "ERROR: h_chisquare[4] is null — was cent-4 data present?" << std::endl;
      return false;
   }

   // Same minimum search as chisquaretest::plottingandformatting (lines 767-806).
   Int_t mbx = -1, mby = -1;
   Double_t minC = h->GetMaximum();
   for (Int_t bx = 1; bx <= h->GetNbinsX(); ++bx) {
      for (Int_t by = 1; by <= h->GetNbinsY(); ++by) {
         Double_t c = h->GetBinContent(bx, by);
         if (c < minC) { minC = c; mbx = bx; mby = by; }
      }
   }
   if (mbx < 1 || mby < 1) {
      std::cerr << "ERROR: no χ² minimum found (empty grid)." << std::endl;
      return false;
   }
   dMass  = h->GetXaxis()->GetBinCenter(mbx);
   dWidth = h->GetYaxis()->GetBinCenter(mby);
   std::cout << "  coarse min χ² = " << minC
             << "  at (Δm, Δσ) = (" << dMass << ", " << dWidth << ")" << std::endl;
   return true;
}

void run_noeff_check()
{
   gStyle->SetOptFit(0);
   gStyle->SetOptStat(0);
   TH1::SetDefaultSumw2();

   const TString outdir   = PP_PBPB_OUTPUT_DIR + "version_2/";
   const TString data_in  = PP_PBPB_OUTPUT_DIR + "data_file.root";
   const TString bkfile   = PP_PBPB_OUTPUT_DIR + "normalized/FA_nominal.root";

   const TString mc_eff    = outdir + "template_PbPb_eff_check.root";
   const TString mc_noeff  = outdir + "template_PbPb_noeff_check.root";
   const TString data_eff  = PP_PBPB_OUTPUT_DIR + "data_file_eff_check.root";
   const TString data_noeff= PP_PBPB_OUTPUT_DIR + "data_file_noeff_check.root";

   std::cout << "=== Repackaging cent-4 (0-100%) data ===" << std::endl;
   if (!make_cent4_data(data_in, "FA_nominal_4",                    data_eff))   return;
   if (!make_cent4_data(data_in, "FA_nominal_inclusive_without_eff", data_noeff)) return;

   double m_eff = 0, w_eff = 0, m_noeff = 0, w_noeff = 0;

   std::cout << "\n=== EFF (efficiency-corrected template + data) ===" << std::endl;
   if (!coarse_fit_cent4(mc_eff, data_eff, bkfile, m_eff, w_eff)) return;

   std::cout << "\n=== NO-EFF (efficiency correction dropped) ===" << std::endl;
   if (!coarse_fit_cent4(mc_noeff, data_noeff, bkfile, m_noeff, w_noeff)) return;

   std::cout << "\n==========================================================" << std::endl;
   std::cout << "  0-100% coarse-grid cross-check  (background: nominal)"      << std::endl;
   std::cout << "----------------------------------------------------------"   << std::endl;
   std::cout << std::fixed << std::setprecision(4);
   std::cout << "                       dMass        dWidth"                    << std::endl;
   std::cout << "  EFF   (nominal):   " << std::setw(8) << m_eff
             << "    " << std::setw(8) << w_eff   << std::endl;
   std::cout << "  NO-EFF         :   " << std::setw(8) << m_noeff
             << "    " << std::setw(8) << w_noeff << std::endl;
   std::cout << "  diff (noeff-eff):  " << std::setw(8) << (m_noeff - m_eff)
             << "    " << std::setw(8) << (w_noeff - w_eff) << std::endl;
   std::cout << "==========================================================" << std::endl;
   std::cout << "NOTE: coarse basis grid (no zoom-in), so absolute values are"  << std::endl;
   std::cout << "      at coarse-grid resolution; the EFF-vs-NO-EFF DIFFERENCE" << std::endl;
   std::cout << "      is the efficiency-correction effect (everything else is" << std::endl;
   std::cout << "      identical). Background reuses the nominal (eff) bk."     << std::endl;
}

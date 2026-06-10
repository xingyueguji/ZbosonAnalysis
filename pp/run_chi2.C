// =============================================================================
// pp/run_chi2.C — driver for the χ² scan (stage 12)
// =============================================================================
// Walkthrough stage 12. Reads the migrated template/data/bk files, scans
// (Δm, Δσ) for the nominal point (and any uncommented systematic variant),
// computes per-(shift, smear) χ² grids, extracts contours, and renders the
// diagnostic plots / per-version summary TGraphs.
//
// Was split across ~/pp_18/{run_chi2.C, newchisquaretest.C, newchisquaretestpp.C}.
// Folded into one file here — the PbPb-side and pp-side wrappers are the two
// functions below, and run_chi2() is the entry point.
//
// All input paths come from pp/paths.h:
//   - PbPb templates:  PP_PBPB_OUTPUT_DIR + "version_<v>/template_PbPb*.root"
//   - pp templates:    PP_PBPB_OUTPUT_DIR + "version_<v>/template_pp*.root"
//   - PbPb data:       PP_PBPB_OUTPUT_DIR + "data_file.root"
//   - pp   data:       PP_OUTPUT_DIR      + "data_file.root"
//   - normalized bk:   PP_PBPB_OUTPUT_DIR + "normalized/FA_<variant>.root"
//
// All outputs (PNG / ROOT) land under PP_CHI2_DIR — see the comment blocks
// inside chisquaretest::plottingandformatting{,pp} for the full tree.
//
// Variant index conventions (preserved from the original):
//   type 1 = Nominal      4 = AcoUp         7 = mass_range
//   type 2 = tnpU         5 = AcoDown       8 = HF_up   (PbPb) / 1D_pT (pp)
//   type 3 = tnpD         6 = Nominal_no_bk 9 = HF_down (PbPb only)
//   version 0 = legacy, 1 = direct fill, 2 = with modification (canonical).
// =============================================================================

#include "chisquaretest.h"

#include "TStyle.h"
#include "TH1.h"

// -----------------------------------------------------------------------------
// PbPb-side wrapper (was newchisquaretest.C).
// -----------------------------------------------------------------------------
void newchisquaretest(int type = 1, int version = 2, bool firsttime = 0)
{
   bool isbk = (type != 6);

   gStyle->SetOptFit(0);
   gStyle->SetOptStat(0);
   TH1::SetDefaultSumw2();

   const TString versiondir = PP_PBPB_OUTPUT_DIR + Form("version_%d/", version);
   const TString mcfile     = versiondir + "template_PbPb.root";
   const TString datafile   = PP_PBPB_OUTPUT_DIR + "data_file.root";

   TString bkfile;
   switch (type) {
      case 1: case 6: bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_nominal.root";    break;
      case 2:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_tnpU.root";       break;
      case 3:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_tnpD.root";       break;
      case 4:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_acoup.root";      break;
      case 5:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_acodown.root";    break;
      case 7:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_mass_range.root"; break;
      case 8:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_HF_up.root";      break;
      case 9:         bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_HF_down.root";    break;
   }

   TString zoominfile;
   switch (type) {
      case 1: zoominfile = versiondir + "template_PbPb_zoomin_nominal.root";         break;
      case 2: zoominfile = versiondir + "template_PbPb_zoomin_tnpU.root";            break;
      case 3: zoominfile = versiondir + "template_PbPb_zoomin_tnpD.root";            break;
      case 4: zoominfile = versiondir + "template_PbPb_zoomin_acoup.root";           break;
      case 5: zoominfile = versiondir + "template_PbPb_zoomin_acodown.root";         break;
      case 6: zoominfile = versiondir + "template_PbPb_zoomin_nominal_no_bksub.root"; break;
      case 7: zoominfile = versiondir + "template_PbPb_zoomin_nominal_range.root";   break;
      case 8: zoominfile = versiondir + "template_PbPb_zoomin_HF_up.root";           break;
      case 9: zoominfile = versiondir + "template_PbPb_zoomin_HF_down.root";         break;
   }

   chisquaretest *ovo = new chisquaretest(mcfile, datafile, bkfile, type, zoominfile, version, /*useless=*/1, firsttime);
   ovo->RebinAll(type);
   ovo->calculatechisq(isbk, /*iszoomin=*/0);
   ovo->calculatechisq(isbk, /*iszoomin=*/1);
   ovo->plottingandformatting(type, version);
}

// -----------------------------------------------------------------------------
// pp-side wrapper (was newchisquaretestpp.C).
// -----------------------------------------------------------------------------
void newchisquaretestpp(int type = 1, int version = 2, bool firsttime = 0)
{
   bool isbk = (type != 6);

   gStyle->SetOptFit(0);
   gStyle->SetOptStat(0);
   TH1::SetDefaultSumw2();

   const TString versiondir = PP_PBPB_OUTPUT_DIR + Form("version_%d/", version);
   const TString datafile   = PP_OUTPUT_DIR + "data_file.root";

   TString mcfile;
   if      (type == 7) mcfile = versiondir + "template_pp_mass_range.root";
   else if (type == 6) mcfile = versiondir + "template_pp_nobk.root";
   else                mcfile = versiondir + "template_pp_bk.root";

   TString bkfile;
   switch (type) {
      case 1: case 6: case 8: bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_nominal.root";    break;
      case 2:                 bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_tnpU.root";       break;
      case 3:                 bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_tnpD.root";       break;
      case 4:                 bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_acoup.root";      break;
      case 5:                 bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_acodown.root";    break;
      case 7:                 bkfile = PP_PBPB_OUTPUT_DIR + "normalized/FA_mass_range.root"; break;
   }

   TString zoominfile;
   switch (type) {
      case 1: zoominfile = versiondir + "template_pp_zoomin_nominal.root";          break;
      case 2: zoominfile = versiondir + "template_pp_zoomin_tnpU.root";             break;
      case 3: zoominfile = versiondir + "template_pp_zoomin_tnpD.root";             break;
      case 4: zoominfile = versiondir + "template_pp_zoomin_acoup.root";            break;
      case 5: zoominfile = versiondir + "template_pp_zoomin_acodown.root";          break;
      case 6: zoominfile = versiondir + "template_pp_zoomin_nominal_no_bksub.root"; break;
      case 7: zoominfile = versiondir + "template_pp_zoomin_nominal_range.root";    break;
      case 8: zoominfile = versiondir + "template_pp_zoomin_nominal_1D_pT.root";    break;
   }

   chisquaretest *ovo = new chisquaretest(mcfile, datafile, bkfile, type, zoominfile, version, firsttime);
   ovo->RebinAllpp(type);
   ovo->calculatechisqpp(isbk);
   ovo->plottingandformattingpp(type, version);
}

// -----------------------------------------------------------------------------
// Entry point. By default only the pp nominal (type=1, version=2) is enabled —
// uncomment additional variants to scan them.
//
// `firsttime` controls whether the constructor calls readlimit() to pick up
// previously saved zoomin scan ranges:
//   - firsttime=1  → SKIP readlimit (cold start; zoomin templates may not yet
//                    exist). Walkthrough stage 10 uses this to seed the
//                    zoomin .txt files from a basis-only χ² scan.
//   - firsttime=0  → read PP_CHI2_DIR/zoomin/version_X/*.txt (default).
//                    Walkthrough stage 14 uses this for the final pass.
// -----------------------------------------------------------------------------
void run_chi2(bool firsttime = 0)
{
   // ----- PbPb side -----
   newchisquaretest(1, 2, firsttime);  // Nominal
   newchisquaretest(2, 2, firsttime);  // tnpU
   newchisquaretest(3, 2, firsttime);  // tnpD
   newchisquaretest(4, 2, firsttime);  // AcoUp
   newchisquaretest(5, 2, firsttime);  // AcoDown
   newchisquaretest(6, 2, firsttime);  // Nominal_no_bk
   newchisquaretest(7, 2, firsttime);  // mass_range
   newchisquaretest(8, 2, firsttime);  // HF_up
   newchisquaretest(9, 2, firsttime);  // HF_down

   // ----- pp side -----
   newchisquaretestpp(1, 2, firsttime);   // Nominal
   newchisquaretestpp(2, 2, firsttime);  // tnpU
   newchisquaretestpp(3, 2, firsttime);  // tnpD
   newchisquaretestpp(4, 2, firsttime);  // AcoUp
   newchisquaretestpp(5, 2, firsttime);  // AcoDown
   newchisquaretestpp(6, 2, firsttime);  // Nominal_no_bk
   newchisquaretestpp(7, 2, firsttime);  // mass_range
   newchisquaretestpp(8, 2, firsttime);  // 1D_pT

   std::cout << "Finished" << std::endl;
}

// =============================================================================
// pp/chisquaretest.h — χ² scan engine (was ~/pp_18/chisquaretest.h)
// =============================================================================
// Walkthrough stage 12. Loads PbPb/pp templates from the migrated output
// dirs, computes per-(Δm, Δσ) χ² grids, extracts contours, and (in
// chisquaretest::plottingandformatting{,pp}) renders the diagnostic plots.
//
// Migrated from ~/pp_18/chisquaretest.h (3456 lines) in three phases:
//
//   PHASE 1: class definition, both constructors, all numerical
//   methods, contour extraction, zoom-in text I/O. Paths swapped to
//   read from $ZANALYSIS/output/{pbpb,pp}/rootfile/ and write zoom-in
//   scan-range files under PP_CHI2_DIR. The "missing-zoomin-file
//   crash" is fixed: Get() results are presence-checked, and a missing
//   input prints a clear error instead of a nullptr Clone() crash.
//
//   PHASE 2 (this file): chisquaretest::plottingandformatting (PbPb)
//   and plottingandformattingpp (pp) are now filled in. All disk
//   outputs are re-rooted under PP_CHI2_DIR (see per-method comment
//   blocks below for the directory tree), and a chi2helpers::
//   ensureParentDir() helper auto-creates variant subdirs before each
//   SaveAs / TFile UPDATE. The vacuum (pre-pT-reweight) template is
//   now read from PP_PBPB_OUTPUT_DIR + "mc_signal.root" instead of
//   the legacy ~/ZBoson_18/rootfile path. openOrWarn/getOrWarn are
//   used for the new external read so a missing file degrades to a
//   skipped vacuum overlay rather than a crash.
//
//   PHASE 3 (deferred): wire up the real pp/run_chi2.C driver +
//   newchisquaretest{,pp}.C wrappers, flip walkthrough.sh stage 12
//   from [OLD] to [NEW].
//
// Migration notes (other than the bug fix and paths):
//   - The class is FA-only (|η| < 2.4); no isEta-branched logic.
//   - Variant index conventions are preserved: type=1 nominal,
//     2 tnpU, 3 tnpD, 4 Acoup, 5 Acodown, 6 nominal_no_bk,
//     7 mass_range, 8 (PbPb) HF_up / (pp) 1D_pT, 9 (PbPb) HF_down.
// =============================================================================
#pragma once

#include "../common/plotting_helper.h"
#include "../common/tdrStyle.C"
#include "../common/CMS_lumi.C"
#include "paths.h"

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TPaveText.h"
#include "TMarker.h"
#include "TSpline.h"
#include "TVector2.h"
#include "TStyle.h"
#include "TMath.h"
#include "TSystem.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

class chisquaretest : public plotting_helper
{
public:
   chisquaretest();
   chisquaretest(TString s1, TString s2, TString s3, int type, TString s4, int version, int useless, bool firsttime = 0);
   chisquaretest(TString s1, TString s2, TString s3, int type, TString s4, int version, bool firsttime = 0);
   ~chisquaretest() {}

   Double_t myownfunctionchi2(TH1D *h1, TH1D *h2);
   Double_t myownfunctionchi2partial(TH1D *h1, TH1D *h2, int position);
   void calculatechisq(bool isbk, bool iszoomin = 0);
   void calculatechisqpp(bool isbk);
   void plottingandformatting(int type, int version);
   void plottingandformattingpp(int type, int version);
   void bincontentcheck(bool isbk);
   void RebinAll(int type);
   TGraph *RemoveInvalidPoints(TGraph *originalGraph);
   TGraph *CombineGraphsToCircle(TGraph *graph1, TGraph *graph2);
   void RebinAllpp(int x);
   Double_t getuncertainty(TH2D *h_1, int type, Int_t minBinX, Int_t minBinY);
   void getcontour(TH2D *h1, int type, Int_t minBinX, Int_t minBinY, Double_t minBinContent, Double_t *arrayleft, Double_t *arrayright);
   void drawcontour(TGraph *onesig_left, TGraph *onesig_right, TGraph *twosig_left, TGraph *twosig_right, int iteration, bool ispp, TString contourtitle, TString contoursaving, int typeofpp = 0, TFile *f1 = nullptr);
   void saveChi2Region(TH2D *hist, int binX_min, int binY_min, int my_case, int iteration, int region_size = 3, bool ispp = true, int version = 2);
   void readlimit(int type, int cent, int version);
   void readlimitpp(int type, int version);
   TH1D *ConvertToDNdx(TH1D *h2);

   static const int nbins_mass_shift = 42;
   static const int nbins_smear      = 42;
   static const int nbins_cent       = 11;

   // Per-iteration scan ranges (set by constructor / readlimit{,pp}).
   double lowbin_mass_shift  = 0.0;
   double highbin_mass_shift = 0.0;
   double lowbin_smear       = 0.0;
   double highbin_smear      = 0.0;

   double h_low_mass_shift  = lowbin_mass_shift  - ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
   double h_high_mass_shift = highbin_mass_shift + ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
   double h_low_smear       = lowbin_smear       - ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;
   double h_high_smear      = highbin_smear      + ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;

   // PbPb data structures.
   TH1D *h_mc_signal[nbins_mass_shift][nbins_smear][nbins_cent];
   TH1D *h_mc_signal_not_rebinned[nbins_mass_shift][nbins_smear][nbins_cent];
   TH1D *h_mc_signal_zoomin[nbins_mass_shift][nbins_smear][nbins_cent];
   TH1D *h_mc_signal_zoomin_not_rebinned[nbins_mass_shift][nbins_smear][nbins_cent];
   TH1D *h_data[nbins_cent];
   TH1D *h_data_bksub_not_rebinned[nbins_cent];
   TH1D *h_mc_bk[nbins_cent];
   TH1D *h_data_bksub[nbins_cent];
   TH2D *h_chisquare[nbins_cent];
   TH2D *h_chisquare_zoomin[nbins_cent];

   Double_t dMass_HI[5];
   Double_t dMass_Err_HI[5];
   Double_t dWidth_HI[5];
   Double_t dWidth_Err_HI[5];
   Double_t xposition_HI[5];
   Double_t xposition_err_HI[5];

   Double_t contour_x_left_onesig_HI[nbins_smear];
   Double_t contour_x_right_onesig_HI[nbins_smear];

   Double_t contour_x_left_before_onesig_HI[nbins_smear] = {};
   Double_t contour_x_left_after_onesig_HI[nbins_smear]  = {};
   Double_t contour_x_right_before_onesig_HI[nbins_smear] = {};
   Double_t contour_x_right_after_onesig_HI[nbins_smear]  = {};
   Double_t contour_x_left_weighted_onesig[nbins_smear]   = {};
   Double_t contour_x_right_weighted_onesig[nbins_smear]  = {};

   Double_t contour_x_left_before_twosig_HI[nbins_smear] = {};
   Double_t contour_x_left_after_twosig_HI[nbins_smear]  = {};
   Double_t contour_x_right_before_twosig_HI[nbins_smear] = {};
   Double_t contour_x_right_after_twosig_HI[nbins_smear]  = {};
   Double_t contour_x_left_weighted_twosig[nbins_smear]   = {};
   Double_t contour_x_right_weighted_twosig[nbins_smear]  = {};

   Double_t localmin_x = 0;
   Double_t localmin_y = 0;

   Double_t contour_y_HI[nbins_cent][nbins_smear] = {};

   Double_t contour_x_left_twosig_HI[6];
   Double_t contour_x_right_twosig_HI[6];

   // pp data structures (23 runperiods, runperiod 22 = inclusive).
   TH1D *h_mc_signal_pp[nbins_mass_shift][nbins_smear][23];
   TH1D *h_mc_signal_pp_zoomin[nbins_mass_shift][nbins_smear];
   TH1D *h_mc_signal_pp_zoomin_not_rebinned[nbins_mass_shift][nbins_smear];
   TH1D *h_data_pp[23];
   TH1D *h_mc_bk_pp = nullptr;
   TH1D *h_data_bksub_pp[23];
   TH2D *h_chisquare_pp[23];
   TH2D *h_chisquare_pp_zoomin = nullptr;

   Double_t dMass_pp[23];
   Double_t dMass_Err_pp[23];
   Double_t dWidth_pp[23];
   Double_t dWidth_Err_pp[23];
   Double_t xposition[23];
   Double_t xposition_err[23];
   Double_t xposition_pp_inclusive     = 1;
   Double_t xposition_pp_inclusive_err = 0;

   TGraphErrors *g_pp_dmass  = nullptr;
   TGraphErrors *g_pp_dwidth = nullptr;
   TGraphErrors *g_HI_dmass  = nullptr;
   TGraphErrors *g_HI_dwidth = nullptr;
   TGraph *g_HI_contour_1sig_left  = nullptr;
   TGraph *g_HI_contour_1sig_right = nullptr;
   TGraph *g_HI_contour_2sig_left  = nullptr;
   TGraph *g_HI_contour_2sig_right = nullptr;

   double chisquarearray[nbins_mass_shift][nbins_smear][nbins_cent] = {};

   TString mcfilepath;
   TString datafilepath;
   TString bkfilepath;

   TCanvas *c_2d_chisquare_ndf[nbins_cent];
   TCanvas *c_2d_chisquare_ndf_zoomin[nbins_cent];
   TCanvas *c_contour_HI[nbins_cent];
   TCanvas *c_data_mc_raw[nbins_cent];
   TCanvas *c_data_data_bk[nbins_cent];

   TCanvas *c_2d_chisquare_ndf_pp[23];
   TCanvas *c_2d_chisquare_ndf_pp_zoomin = nullptr;
   TCanvas *c_data_mc_raw_pp[23];
   TCanvas *c_data_data_bk_pp[23];

   TFile *mcfile        = nullptr;
   TFile *datafile      = nullptr;
   TFile *bkfile        = nullptr;
   TFile *mcfile_zoomin = nullptr;

   // PbPb per-centrality raw scan ranges (used by the first iteration before
   // a zoom-in scan-range file exists).
   double raw_mass_shift_array_low[nbins_cent]  = {-0.24, -0.32, -0.34, -0.25, -0.22, -0.26, -0.28, -0.38, -0.25, -0.25, -0.28};
   double raw_mass_shift_array_high[nbins_cent] = {-0.02, -0.06, -0.04,  0.02, -0.08, -0.02,  0.08, -0.08,  0.02,  0.00, -0.04};
   double raw_mass_smear_array_low[nbins_cent]  = {-0.10,  0.055, -0.20,  0.10,  0.06, -0.14, -0.10, -0.10,  0.05, -0.10,  0.05};
   double raw_mass_smear_array_high[nbins_cent] = { 0.30,  0.50,   0.30,  0.65,  0.36,  0.30,  0.40,  0.40,  0.50,  0.35,  0.40};

   // Zoom-in scan ranges populated by readlimit / readlimitpp.
   double placeholder_mass_shift_array_low_zoomin  = 0;
   double placeholder_mass_shift_array_high_zoomin = 0;
   double placeholder_mass_smear_array_low_zoomin  = 0;
   double placeholder_mass_smear_array_high_zoomin = 0;

   double placeholder_pp_mass_shift_array_low_zoomin  = 0;
   double placeholder_pp_mass_shift_array_high_zoomin = 0;
   double placeholder_pp_mass_smear_array_low_zoomin  = 0;
   double placeholder_pp_mass_smear_array_high_zoomin = 0;

   // pp raw scan ranges (per sub-variant of the with/without-background fit).
   double raw_pp_mass_shift_low_with_bk  = -0.13;
   double raw_pp_mass_shift_high_with_bk = -0.06;
   double raw_pp_smear_low_with_bk       =  0.00;
   double raw_pp_smear_high_with_bk      = +0.10;

   double raw_pp_mass_shift_low_without_bk  = -0.12;
   double raw_pp_mass_shift_high_without_bk = -0.065;
   double raw_pp_smear_low_without_bk       =  0.07;
   double raw_pp_smear_high_without_bk      = +0.13;

   double raw_pp_mass_shift_low_mass_range  = -0.12;
   double raw_pp_mass_shift_high_mass_range = -0.07;
   double raw_pp_smear_low_mass_range       =  0.01;
   double raw_pp_smear_high_mass_range      =  0.12;
};

// =============================================================================
// Construction helpers
// =============================================================================
namespace chi2helpers
{
   // Open a ROOT file in READ mode, returning nullptr on failure.
   inline TFile *openOrWarn(const TString &path, const char *who)
   {
      TFile *f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) {
         std::cerr << "[chisquaretest::" << who << "] ERROR: cannot open " << path << std::endl;
         if (f) { f->Close(); delete f; }
         return nullptr;
      }
      return f;
   }

   // Get a key from a TFile, returning nullptr (with a diagnostic) if the
   // file is missing or the key is absent. Caller must check.
   template <typename T>
   inline T *getOrWarn(TFile *f, const TString &key, const char *who)
   {
      if (!f) return nullptr;
      T *obj = (T *)f->Get(key);
      if (!obj) {
         std::cerr << "[chisquaretest::" << who << "] WARN: key '" << key
                   << "' not found in " << f->GetName() << std::endl;
      }
      return obj;
   }

   // Recursively create the directory portion of `path`, so the file it
   // names can be written without ENOENT. Used by plottingandformatting{,pp}
   // before every SaveAs / TFile UPDATE call (the variant subdirs under
   // PP_CHI2_DIR don't pre-exist).
   inline void ensureParentDir(const TString &path)
   {
      TString dir = gSystem->DirName(path.Data());
      if (dir.Length() > 0 && dir != ".") gSystem->mkdir(dir, kTRUE);
   }
}

chisquaretest::chisquaretest() {}

// -----------------------------------------------------------------------------
// PbPb constructor (was newchisquaretest's call site). The `int useless` is
// retained for source compatibility with the original wrapper.
// -----------------------------------------------------------------------------
chisquaretest::chisquaretest(TString s1, TString s2, TString s3, int type, TString s4, int version, int useless, bool firsttime)
{
   mcfilepath              = s1;
   datafilepath            = s2;
   bkfilepath              = s3;
   TString mcfilepathzoomin = s4;

   mcfile        = chi2helpers::openOrWarn(mcfilepath,        "ctor[PbPb] mcfile");
   datafile      = chi2helpers::openOrWarn(datafilepath,      "ctor[PbPb] datafile");
   bkfile        = chi2helpers::openOrWarn(bkfilepath,        "ctor[PbPb] bkfile");
   mcfile_zoomin = chi2helpers::openOrWarn(mcfilepathzoomin,  "ctor[PbPb] mcfile_zoomin");

   for (int i = 0; i < 5; i++) {
      xposition_HI[i]     = i + 1;
      xposition_err_HI[i] = 0;
   }

   for (int cent = 0; cent < nbins_cent; cent++) {
      this->lowbin_mass_shift  = raw_mass_shift_array_low[cent];
      this->highbin_mass_shift = raw_mass_shift_array_high[cent];
      this->lowbin_smear       = raw_mass_smear_array_low[cent];
      this->highbin_smear      = raw_mass_smear_array_high[cent];

      this->h_low_mass_shift  = lowbin_mass_shift  - ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
      this->h_high_mass_shift = highbin_mass_shift + ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
      this->h_low_smear       = lowbin_smear       - ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;
      this->h_high_smear      = highbin_smear      + ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;

      if (!firsttime) {
         readlimit(type, cent, version);
      }

      double h_low_mass_shift_zoomin  = placeholder_mass_shift_array_low_zoomin  - ((placeholder_mass_shift_array_high_zoomin - placeholder_mass_shift_array_low_zoomin) / (nbins_mass_shift - 1)) / 2;
      double h_high_mass_shift_zoomin = placeholder_mass_shift_array_high_zoomin + ((placeholder_mass_shift_array_high_zoomin - placeholder_mass_shift_array_low_zoomin) / (nbins_mass_shift - 1)) / 2;
      double h_low_smear_zoomin       = placeholder_mass_smear_array_low_zoomin  - ((placeholder_mass_smear_array_high_zoomin - placeholder_mass_smear_array_low_zoomin) / (nbins_smear - 1)) / 2;
      double h_high_smear_zoomin      = placeholder_mass_smear_array_high_zoomin + ((placeholder_mass_smear_array_high_zoomin - placeholder_mass_smear_array_low_zoomin) / (nbins_smear - 1)) / 2;

      for (int i = 0; i < nbins_smear; i++) {
         double bincenter = ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;
         contour_y_HI[cent][i] = 2 * (i) * bincenter + lowbin_smear;
      }

      c_2d_chisquare_ndf[cent]        = new TCanvas(Form("c_2d_chisquare_ndf_%i", cent),        "", 3200, 2400);
      c_2d_chisquare_ndf_zoomin[cent] = new TCanvas(Form("c_2d_chisquare_ndf_zoomin_%i", cent), "", 3200, 2400);
      c_data_mc_raw[cent]             = new TCanvas(Form("c_data_mc_raw_%i", cent),             "", 1000, 1000);
      c_data_data_bk[cent]            = new TCanvas(Form("c_data_data_bk_%i", cent),            "",  800,  600);
      c_contour_HI[cent]              = new TCanvas(Form("c_contour_HI_%i", cent),              "",  800,  600);

      TString data_key;
      switch (type) {
         case 1: case 6: data_key = Form("FA_nominal_%i",    cent); break;
         case 2:         data_key = Form("FA_tnpU_%i",       cent); break;
         case 3:         data_key = Form("FA_tnpD_%i",       cent); break;
         case 4:         data_key = Form("FA_AcoUp_%i",      cent); break;
         case 5:         data_key = Form("FA_AcoDown_%i",    cent); break;
         case 7:         data_key = Form("FA_mass_range_%i", cent); break;
         case 8:         data_key = Form("FA_HF_up_%i",      cent); break;
         case 9:         data_key = Form("FA_HF_down_%i",    cent); break;
      }
      h_data[cent]    = chi2helpers::getOrWarn<TH1D>(datafile, data_key, "ctor[PbPb] h_data");
      h_mc_bk[cent]   = chi2helpers::getOrWarn<TH1D>(bkfile,   Form("Normalized_mc_bk_%i", cent), "ctor[PbPb] h_mc_bk");

      h_chisquare[cent]        = new TH2D(Form("h_chisquare_%i", cent),        Form("Cent_%.1f_%.1f", this->cenlowlimit[cent], this->cenhighlimit[cent]), nbins_mass_shift, h_low_mass_shift,        h_high_mass_shift,        nbins_smear, h_low_smear,        h_high_smear);
      h_chisquare_zoomin[cent] = new TH2D(Form("h_chisquare_%i_zoomin", cent), "",                                                                       nbins_mass_shift, h_low_mass_shift_zoomin, h_high_mass_shift_zoomin, nbins_smear, h_low_smear_zoomin, h_high_smear_zoomin);

      if (!h_data[cent] || !h_mc_bk[cent]) {
         std::cerr << "[chisquaretest::ctor[PbPb]] FATAL: missing input histograms for cent " << cent << " — skipping this centrality." << std::endl;
         continue;
      }

      this->areanormalize(h_data[cent]);
      h_data_bksub[cent] = (TH1D *)h_data[cent]->Clone(Form("h_data_bksub_%i", cent));
      h_data_bksub[cent]->Add(h_mc_bk[cent], -1);
      this->areanormalize(h_data_bksub[cent]);
      h_data_bksub_not_rebinned[cent] = (TH1D *)h_data_bksub[cent]->Clone(Form("h_data_bksub_not_rebinned_%i", cent));

      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            TString tmpl_key;
            switch (type) {
               case 1: case 2: case 3: case 6: case 8: case 9: tmpl_key = Form("template_FA_nominal_%i_%i_%i",    shift, smear, cent); break;
               case 4:                                         tmpl_key = Form("template_FA_acoup_%i_%i_%i",      shift, smear, cent); break;
               case 5:                                         tmpl_key = Form("template_FA_acodown_%i_%i_%i",    shift, smear, cent); break;
               case 7:                                         tmpl_key = Form("template_FA_mass_range_%i_%i_%i", shift, smear, cent); break;
            }

            h_mc_signal[shift][smear][cent]        = chi2helpers::getOrWarn<TH1D>(mcfile,        tmpl_key, "ctor[PbPb] h_mc_signal");
            h_mc_signal_zoomin[shift][smear][cent] = chi2helpers::getOrWarn<TH1D>(mcfile_zoomin, tmpl_key, "ctor[PbPb] h_mc_signal_zoomin");

            if (type == 1 || type == 2 || type == 3 || type == 6 || type == 8 || type == 9) {
               if (h_mc_signal[shift][smear][cent]) {
                  h_mc_signal_not_rebinned[shift][smear][cent] = (TH1D *)h_mc_signal[shift][smear][cent]->Clone(Form("template_FA_nominal_clone_%i_%i_%i", shift, smear, cent));
               }
               if (h_mc_signal_zoomin[shift][smear][cent]) {
                  h_mc_signal_zoomin_not_rebinned[shift][smear][cent] = (TH1D *)h_mc_signal_zoomin[shift][smear][cent]->Clone(Form("template_FA_nominal_zoomin_clone_%i_%i_%i", shift, smear, cent));
               }
            }

            if (h_mc_signal[shift][smear][cent])        this->areanormalize(h_mc_signal[shift][smear][cent]);
            if (h_mc_signal_zoomin[shift][smear][cent]) this->areanormalize(h_mc_signal_zoomin[shift][smear][cent]);
            if ((type == 1 || type == 2 || type == 3 || type == 6 || type == 8 || type == 9) && h_mc_signal_not_rebinned[shift][smear][cent]) {
               this->areanormalize(h_mc_signal_not_rebinned[shift][smear][cent]);
            }
         }
      }
   }
}

// -----------------------------------------------------------------------------
// pp constructor (was newchisquaretestpp's call site).
// -----------------------------------------------------------------------------
chisquaretest::chisquaretest(TString s1, TString s2, TString s3, int type, TString s4, int version, bool firsttime)
{
   mcfilepath               = s1;
   datafilepath             = s2;
   bkfilepath               = s3;
   TString mcfile_zoomin_path = s4;

   mcfile        = chi2helpers::openOrWarn(mcfilepath,         "ctor[pp] mcfile");
   datafile      = chi2helpers::openOrWarn(datafilepath,       "ctor[pp] datafile");
   bkfile        = chi2helpers::openOrWarn(bkfilepath,         "ctor[pp] bkfile");
   mcfile_zoomin = chi2helpers::openOrWarn(mcfile_zoomin_path, "ctor[pp] mcfile_zoomin");

   if (type == 6) {
      this->lowbin_mass_shift  = raw_pp_mass_shift_low_without_bk;
      this->highbin_mass_shift = raw_pp_mass_shift_high_without_bk;
      this->lowbin_smear       = raw_pp_smear_low_without_bk;
      this->highbin_smear      = raw_pp_smear_high_without_bk;
   } else if (type == 7) {
      this->lowbin_mass_shift  = raw_pp_mass_shift_low_mass_range;
      this->highbin_mass_shift = raw_pp_mass_shift_high_mass_range;
      this->lowbin_smear       = raw_pp_smear_low_mass_range;
      this->highbin_smear      = raw_pp_smear_high_mass_range;
   } else {
      this->lowbin_mass_shift  = raw_pp_mass_shift_low_with_bk;
      this->highbin_mass_shift = raw_pp_mass_shift_high_with_bk;
      this->lowbin_smear       = raw_pp_smear_low_with_bk;
      this->highbin_smear      = raw_pp_smear_high_with_bk;
   }

   this->h_low_mass_shift  = lowbin_mass_shift  - ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
   this->h_high_mass_shift = highbin_mass_shift + ((highbin_mass_shift - lowbin_mass_shift) / (nbins_mass_shift - 1)) / 2;
   this->h_low_smear       = lowbin_smear       - ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;
   this->h_high_smear      = highbin_smear      + ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;

   if (!firsttime) {
      readlimitpp(type, version);
   }

   double h_low_mass_shift_zoomin  = placeholder_pp_mass_shift_array_low_zoomin  - ((placeholder_pp_mass_shift_array_high_zoomin - placeholder_pp_mass_shift_array_low_zoomin) / (nbins_mass_shift - 1)) / 2;
   double h_high_mass_shift_zoomin = placeholder_pp_mass_shift_array_high_zoomin + ((placeholder_pp_mass_shift_array_high_zoomin - placeholder_pp_mass_shift_array_low_zoomin) / (nbins_mass_shift - 1)) / 2;
   double h_low_smear_zoomin       = placeholder_pp_mass_smear_array_low_zoomin  - ((placeholder_pp_mass_smear_array_high_zoomin - placeholder_pp_mass_smear_array_low_zoomin) / (nbins_smear - 1)) / 2;
   double h_high_smear_zoomin      = placeholder_pp_mass_smear_array_high_zoomin + ((placeholder_pp_mass_smear_array_high_zoomin - placeholder_pp_mass_smear_array_low_zoomin) / (nbins_smear - 1)) / 2;

   h_mc_bk_pp = chi2helpers::getOrWarn<TH1D>(bkfile, "Normalized_mc_bk_4", "ctor[pp] h_mc_bk_pp");

   for (int i = 0; i < nbins_smear; i++) {
      double bincenter = ((highbin_smear - lowbin_smear) / (nbins_smear - 1)) / 2;
      contour_y_HI[4][i] = 2 * (i) * bincenter + lowbin_smear;
   }

   for (int runperiod = 0; runperiod < 23; runperiod++) {
      if (runperiod == 22) {
         c_2d_chisquare_ndf_pp_zoomin = new TCanvas(Form("c_2d_chisquare_ndf_pp_zoomin_%i", 22), "", 3200, 2400);
      }
      c_2d_chisquare_ndf_pp[runperiod] = new TCanvas(Form("c_2d_chisquare_ndf_pp_%i", runperiod), "", 3200, 2400);
      c_data_mc_raw_pp[runperiod]      = new TCanvas(Form("c_data_mc_raw_pp_%i", runperiod),     "",  800,  600);
      c_data_data_bk_pp[runperiod]     = new TCanvas(Form("c_data_data_bk_pp_%i", runperiod),    "",  800,  600);

      TString data_key;
      switch (type) {
         case 1: case 6: data_key = (runperiod == 22) ? TString("FA_nominal_inclusive")          : TString(Form("FA_nominal_%i",    runperiod)); break;
         case 2:         data_key = (runperiod == 22) ? TString("FA_tnpU_inclusive")             : TString(Form("FA_tnpU_%i",       runperiod)); break;
         case 3:         data_key = (runperiod == 22) ? TString("FA_tnpD_inclusive")             : TString(Form("FA_tnpD_%i",       runperiod)); break;
         case 4:         data_key = (runperiod == 22) ? TString("FA_AcoUp_inclusive")            : TString(Form("FA_AcoUp_%i",      runperiod)); break;
         case 5:         data_key = (runperiod == 22) ? TString("FA_AcoDown_inclusive")          : TString(Form("FA_AcoDown_%i",    runperiod)); break;
         case 7:         data_key = (runperiod == 22) ? TString("FA_mass_range_inclusive")       : TString(Form("FA_mass_range_%i", runperiod)); break;
         case 8:         data_key = (runperiod == 22) ? TString("FA_nominal_inclusive_1D_pT")    : TString(Form("FA_1D_pT_%i",      runperiod)); break;
      }
      h_data_pp[runperiod] = chi2helpers::getOrWarn<TH1D>(datafile, data_key, "ctor[pp] h_data_pp");

      h_chisquare_pp[runperiod] = new TH2D(Form("h_chisquare_pp_%i", runperiod), Form("h_chisquare_pp_%i", runperiod),
                                           nbins_mass_shift, h_low_mass_shift, h_high_mass_shift,
                                           nbins_smear,      h_low_smear,      h_high_smear);
      if (runperiod == 22) {
         h_chisquare_pp_zoomin = new TH2D(Form("h_chisquare_pp_zoomin_%i", 22), "",
                                          nbins_mass_shift, h_low_mass_shift_zoomin, h_high_mass_shift_zoomin,
                                          nbins_smear,      h_low_smear_zoomin,      h_high_smear_zoomin);
      }

      if (!h_data_pp[runperiod] || !h_mc_bk_pp) {
         std::cerr << "[chisquaretest::ctor[pp]] FATAL: missing input histograms for runperiod " << runperiod << " — skipping." << std::endl;
         continue;
      }

      this->areanormalize(h_data_pp[runperiod]);
      h_data_bksub_pp[runperiod] = (TH1D *)h_data_pp[runperiod]->Clone();
      h_data_bksub_pp[runperiod]->Add(h_mc_bk_pp, -1);
      this->areanormalize(h_data_bksub_pp[runperiod]);
      h_data_bksub_pp[runperiod]->SetName(Form("%s_bksub", h_data_pp[runperiod]->GetName()));

      xposition[runperiod]     = runperiod + 1;
      xposition_err[runperiod] = 0;

      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            TString tmpl_key;
            switch (type) {
               case 1: case 2: case 3: case 6: case 8: tmpl_key = Form("template_FA_nominal_%i_%i_%i",    shift, smear, 4); break;
               case 4:                                 tmpl_key = Form("template_FA_acoup_%i_%i_%i",      shift, smear, 4); break;
               case 5:                                 tmpl_key = Form("template_FA_acodown_%i_%i_%i",    shift, smear, 4); break;
               case 7:                                 tmpl_key = Form("template_FA_mass_range_%i_%i_%i", shift, smear, 4); break;
            }
            h_mc_signal_pp[shift][smear][runperiod] = chi2helpers::getOrWarn<TH1D>(mcfile, tmpl_key, "ctor[pp] h_mc_signal_pp");
            if (h_mc_signal_pp[shift][smear][runperiod]) {
               this->areanormalize(h_mc_signal_pp[shift][smear][runperiod]);
            }
            if (runperiod == 22) {
               h_mc_signal_pp_zoomin[shift][smear] = chi2helpers::getOrWarn<TH1D>(mcfile_zoomin, tmpl_key, "ctor[pp] h_mc_signal_pp_zoomin");
               if (h_mc_signal_pp_zoomin[shift][smear]) {
                  h_mc_signal_pp_zoomin_not_rebinned[shift][smear] = (TH1D *)h_mc_signal_pp_zoomin[shift][smear]->Clone(Form("h_mc_signal_pp_zoomin_not_rebinned_clone_%i_%i", shift, smear));
                  this->areanormalize(h_mc_signal_pp_zoomin[shift][smear]);
               }
            }
         }
      }
   }
}

// =============================================================================
// χ² computation (PbPb)
// =============================================================================
void chisquaretest::calculatechisq(bool isbk, bool iszoomin)
{
   for (int cent = 0; cent < nbins_cent; cent++) {
      if (!h_data[cent] || !h_data_bksub[cent]) continue;

      for (int i = 1; i <= h_data[cent]->GetNbinsX(); i++) {
         if (TMath::Power((h_data[cent]->GetBinError(i)), 2) == 0)
            std::cout << "Zero Error for bin " << i << std::endl;
      }

      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            TH1D *mc = iszoomin ? h_mc_signal_zoomin[shift][smear][cent] : h_mc_signal[shift][smear][cent];
            if (!mc) continue;

            double chisquarevalue = isbk
               ? myownfunctionchi2(h_data_bksub[cent], mc)
               : myownfunctionchi2(h_data[cent],       mc);

            std::ostringstream stream;
            stream << std::fixed << std::setprecision(4) << chisquarevalue;
            double formattedBinContent = std::stod(stream.str());

            if (!iszoomin) h_chisquare[cent]        ->SetBinContent(shift + 1, smear + 1, formattedBinContent);
            if ( iszoomin) h_chisquare_zoomin[cent] ->SetBinContent(shift + 1, smear + 1, formattedBinContent);
         }
      }
   }
}

// =============================================================================
// χ² computation (pp)
// =============================================================================
void chisquaretest::calculatechisqpp(bool isbk)
{
   for (int runperiod = 0; runperiod < 23; runperiod++) {
      if (!h_data_pp[runperiod] || !h_data_bksub_pp[runperiod]) continue;

      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            TH1D *mc = h_mc_signal_pp[shift][smear][runperiod];
            if (!mc) continue;

            double chisquarevalue        = 0;
            double chisquarevalue_zoomin = 0;

            if (isbk) {
               chisquarevalue = myownfunctionchi2(h_data_bksub_pp[runperiod], mc);
               if (runperiod == 22 && h_mc_signal_pp_zoomin[shift][smear]) {
                  chisquarevalue_zoomin = myownfunctionchi2(h_data_bksub_pp[22], h_mc_signal_pp_zoomin[shift][smear]);
               }
            } else {
               chisquarevalue = myownfunctionchi2(h_data_pp[runperiod], mc);
               if (runperiod == 22 && h_mc_signal_pp_zoomin[shift][smear]) {
                  chisquarevalue_zoomin = myownfunctionchi2(h_data_pp[22], h_mc_signal_pp_zoomin[shift][smear]);
               }
            }

            std::ostringstream stream, stream_zoomin;
            stream        << std::fixed << std::setprecision(4) << chisquarevalue;
            stream_zoomin << std::fixed << std::setprecision(4) << chisquarevalue_zoomin;
            double formattedBinContent        = std::stod(stream.str());
            double formattedBinContent_zoomin = std::stod(stream_zoomin.str());

            h_chisquare_pp[runperiod]->SetBinContent(shift + 1, smear + 1, formattedBinContent);
            if (runperiod == 22 && h_chisquare_pp_zoomin) {
               h_chisquare_pp_zoomin->SetBinContent(shift + 1, smear + 1, formattedBinContent_zoomin);
            }
         }
      }
   }
}

// =============================================================================
// Plotting + canvas formatting (PbPb).
// -----------------------------------------------------------------------------
// All disk outputs are rooted under PP_CHI2_DIR (== $ZANALYSIS/output/pp/chi2/):
//
//   PP_CHI2_DIR + "pbpb/version_<v>/chi2plots/raw/<variant>/..."
//   PP_CHI2_DIR + "pbpb/version_<v>/datamc/raw/<variant>/..."
//   PP_CHI2_DIR + "pbpb/version_<v>/datadata/raw/..."
//   PP_CHI2_DIR + "pbpb/version_<v>/contour/raw/..."
//   PP_CHI2_DIR + "contourrootfile/everything.root"        (all contour TGraphs)
//   PP_CHI2_DIR + "bestfittemplaterootfile/template.root"  (best-fit minima)
//   PP_CHI2_DIR + "All_plots_version_<v>.root"             (dM/dWidth TGraphs)
//
// The vacuum (pre-pT-reweight) template comes from the migrated PbPb side:
//   PP_PBPB_OUTPUT_DIR + "mc_signal.root"  (key: FA_nominal_<cent>)
// =============================================================================
void chisquaretest::plottingandformatting(int type, int version)
{
   TString chi2_title;
   TString chi2_saving_path;
   TString chi2_saving_path_zoomin;
   TString data_mc_title;
   TString data_data_title;
   TString data_mc_saving_path;
   TString data_data_saving_path;
   TString contour_saving_path;
   TString prefix;

   // type 1 = nominal, 2 = tnpU, 3 = tnpD, 4 = AcoUp, 5 = AcoDown,
   // 6 = Nominal_no_bk, 7 = mass_range, 8 = HF_up, 9 = HF_down.
   prefix = PP_CHI2_DIR + Form("pbpb/version_%d", version);

   if (type == 1) {
      chi2_title = "PbPb, |#eta| < 2.4, Nominal, centrality: (%.1f-%.1f)";
      data_mc_title = "WholeAcceptance, Nominal, Cent:(%.1f-%.1f)";
      data_data_title = "Raw_Nominal_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal/Raw_Nominal_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal/Raw_Nominal_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal/Raw_Nominal_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Nominal_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Nominal_%.1f_%.1f.png";
   }
   if (type == 2) {
      chi2_title = "PbPb, |#eta| < 2.4, tnpU, centrality: (%.1f-%.1f)";
      data_mc_title = "WholeAcceptance, tnpU, Cent:(%.1f-%.1f)";
      data_data_title = "Raw_tnpU_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/tnpU/Raw_tnpU_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/tnpU/Raw_tnpU_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/tnpU/Raw_tnpU_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_tnpU_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_tnpU_%.1f_%.1f.png";
   }
   if (type == 3) {
      chi2_title = "PbPb, |#eta| < 2.4, tnpD, centrality: (%.1f-%.1f)";
      data_mc_title = "WholeAcceptance, tnpD, Cent:(%.1f-%.1f)";
      data_data_title = "Raw_tnpD_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/tnpD/Raw_tnpD_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/tnpD/Raw_tnpD_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/tnpD/Raw_tnpD_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_tnpD_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_tnpD_%.1f_%.1f.png";
   }
   if (type == 4) {
      chi2_title = "PbPb, |#eta| < 2.4, AcoUp, centrality: (%.1f-%.1f)";
      data_mc_title = "WholeAcceptance, AcoUp, Cent:(%.1f-%.1f)";
      data_data_title = "Raw_Acoup_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/Acoup/Raw_Acoup_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Acoup/Raw_Acoup_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Acoup/Raw_Acoup_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Acoup_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Acoup_%.1f_%.1f.png";
   }
   if (type == 5) {
      chi2_title = "PbPb, |#eta| < 2.4, Acodown, centrality: (%.1f-%.1f)";
      data_mc_title = "WholeAcceptance, Acodown, Cent:(%.1f-%.1f)";
      data_data_title = "Raw_Acodown_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/Acodown/Raw_Acodown_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Acodown/Raw_Acodown_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Acodown/Raw_Acodown_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Acodown_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Acodown_%.1f_%.1f.png";
   }
   if (type == 6) {
      chi2_title = "PbPb, |#eta| < 2.4, Nominal no bk, centrality: (%.1f-%.1f)";
      data_mc_title = "|#eta| < 2.4, Nominal no bk, centrality: (%.1f-%.1f)";
      data_data_title = "Raw_Nominal_no_bk_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal_no_bk/Raw_nominal_no_bk_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal_no_bk/Raw_nominal_no_bk_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal_no_bk/Raw_nominal_no_bk_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_nominal_no_bk_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_nominal_no_bk_%.1f_%.1f.png";
   }
   if (type == 7) {
      chi2_title = "PbPb, |#eta| < 2.4, Nominal mass range, centrality: (%.1f-%.1f)";
      data_mc_title = "|#eta| < 2.4, Nominal mass range, centrality: (%.1f-%.1f)";
      data_data_title = "Raw_Nominal_mass_range_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal_mass_range/Raw_nominal_mass_range_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal_mass_range/Raw_nominal_mass_range_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal_mass_range/Raw_nominal_mass_range_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_nominal_mass_range_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/raw_nominal_mass_range_%.1f_%.1f.png";
   }
   if (type == 8) {
      chi2_title = "PbPb, |#eta| < 2.4, HF up, centrality: (%.1f-%.1f)";
      data_mc_title = "|#eta| < 2.4, HF up, centrality: (%.1f-%.1f)";
      data_data_title = "Raw_HF_up_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/HFup/Raw_HF_up_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/HFup/Raw_HF_up_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/HFup/Raw_HF_up_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_HF_up_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/Raw_HF_up_%.1f_%.1f.png";
   }
   if (type == 9) {
      chi2_title = "PbPb, |#eta| < 2.4, HF down, centrality: (%.1f-%.1f)";
      data_mc_title = "|#eta| < 2.4, HF down, centrality: (%.1f-%.1f)";
      data_data_title = "Raw_HF_down_%.1f_%.1f";
      chi2_saving_path        = prefix + "/chi2plots/raw/HFdown/Raw_HF_down_%.1f_%.1f.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/HFdown/Raw_HF_down_%.1f_%.1f_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/HFdown/Raw_HF_down_%.1f_%.1f.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_HF_down_%.1f_%.1f.png";
      contour_saving_path     = prefix + "/contour/raw/Raw_HF_down_%.1f_%.1f.png";
   }

   const TString contourfile_path     = PP_CHI2_DIR + "contourrootfile/everything.root";
   const TString besttemplate_path    = PP_CHI2_DIR + "bestfittemplaterootfile/template.root";
   chi2helpers::ensureParentDir(contourfile_path);
   chi2helpers::ensureParentDir(besttemplate_path);

   // First-pass guard. When walkthrough stage 10 (run_chi2(firsttime=1)) runs
   // before the zoomin templates exist, the constructor's openOrWarn leaves
   // mcfile_zoomin == nullptr and h_chisquare_zoomin / h_mc_signal_zoomin are
   // never populated. In that mode we skip the zoom-in pad + best-template
   // write + zoom-in SaveAs, and fall back to the coarse minimum for the
   // per-cent dMass/dWidth extraction. (Stage 14 reruns with full zoomin
   // templates and overwrites these values.)
   const bool has_zoomin = (mcfile_zoomin != nullptr);
   if (!has_zoomin) {
      std::cout << "[plottingandformatting] first-pass mode (no zoomin templates loaded) — "
                   "zoom-in pad / best-template write / zoom-in SaveAs skipped; "
                   "dMass/dWidth fall back to the coarse minimum." << std::endl;
   }

   for (int cent = 0; cent < nbins_cent; cent++) {
      // Chi2/ndf plot.
      c_2d_chisquare_ndf[cent]->cd();
      gStyle->SetPalette(kRainBow);
      h_chisquare[cent]->SetTitle(Form(chi2_title, this->cenlowlimit[cent], this->cenhighlimit[cent]));
      h_chisquare[cent]->SetTitleFont(42);
      h_chisquare[cent]->Draw("COLZ");
      h_chisquare[cent]->GetXaxis()->SetNdivisions(21, 0, 0);
      h_chisquare[cent]->GetYaxis()->SetNdivisions(21, 0, 0);
      h_chisquare[cent]->GetXaxis()->SetLabelSize(0.02);
      h_chisquare[cent]->GetYaxis()->SetLabelSize(0.02);
      h_chisquare[cent]->GetXaxis()->SetTitle("Mass Shifted Amount (GeV)");
      h_chisquare[cent]->GetYaxis()->SetTitle("Width Shifted Amount (GeV)");

      for (int j = 1; j <= nbins_mass_shift; j++) {
         for (int k = 1; k <= nbins_smear; k++) {
            double xlow = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(k);
            double xup  = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(k);
            double ylow = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(j);
            double yup  = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(j);
            TBox *box = new TBox(xlow, ylow, xup, yup);
            box->SetFillStyle(0);
            box->SetLineColor(kBlack);
            box->SetLineWidth(1);
            box->Draw("same");
         }
      }

      Int_t minBinX = -1, minBinY = -1;
      Double_t minContent = h_chisquare[cent]->GetMaximum();
      for (Int_t binX = 1; binX <= h_chisquare[cent]->GetNbinsX(); ++binX) {
         for (Int_t binY = 1; binY <= h_chisquare[cent]->GetNbinsY(); ++binY) {
            Double_t content = h_chisquare[cent]->GetBinContent(binX, binY);
            if (content < minContent) {
               minContent = content;
               minBinX = binX;
               minBinY = binY;
            }
         }
      }
      std::cout << "Minimum is " << h_chisquare[cent]->GetBinContent(minBinX, minBinY) << std::endl;

      // Export the minimum region into the zoom-in scan-range file (read on
      // the next iteration by readlimit) and walk the χ² contour bands.
      this->saveChi2Region(h_chisquare[cent], minBinX, minBinY, type, cent, 3, false, version);
      this->getcontour(h_chisquare[cent], 1, minBinX, minBinY, minContent,
                       contour_x_left_onesig_HI, contour_x_right_onesig_HI);

      g_HI_contour_1sig_left  = new TGraph(nbins_smear, contour_x_left_weighted_onesig,  contour_y_HI[cent]);
      g_HI_contour_1sig_right = new TGraph(nbins_smear, contour_x_right_weighted_onesig, contour_y_HI[cent]);
      g_HI_contour_2sig_left  = new TGraph(nbins_smear, contour_x_left_weighted_twosig,  contour_y_HI[cent]);
      g_HI_contour_2sig_right = new TGraph(nbins_smear, contour_x_right_weighted_twosig, contour_y_HI[cent]);

      TString T_contour_saving_path = Form(contour_saving_path, cenlowlimit[cent], cenhighlimit[cent]);
      TString T_chi2_title          = Form(chi2_title,          cenlowlimit[cent], cenhighlimit[cent]);
      chi2helpers::ensureParentDir(T_contour_saving_path);

      TFile *contourfile = new TFile(contourfile_path, "UPDATE");
      this->drawcontour(g_HI_contour_1sig_left, g_HI_contour_1sig_right,
                        g_HI_contour_2sig_left, g_HI_contour_2sig_right,
                        cent, false, T_chi2_title, T_contour_saving_path, 0, contourfile);

      Double_t xMin = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(minBinX);
      Double_t xMax = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(minBinX);
      Double_t yMin = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(minBinY);
      Double_t yMax = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(minBinY);
      Double_t xCenter = h_chisquare[cent]->GetXaxis()->GetBinCenter(minBinX);
      Double_t yCenter = h_chisquare[cent]->GetYaxis()->GetBinCenter(minBinY);

      // Draw the left/right contour bands as colored TBoxes.
      for (int nbinssmearing = 1; nbinssmearing <= nbins_smear; ++nbinssmearing) {
         c_2d_chisquare_ndf[cent]->cd();

         Double_t xMin_left_1 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_left_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMin_left_2 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_left_after_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_left_1 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_left_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_left_2 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_left_after_onesig_HI[nbinssmearing - 1]);
         Double_t yMin_left_1 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_left_2 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_left_1 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_left_2 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_right_1 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_right_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMin_right_2 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_right_after_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_right_1 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_right_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_right_2 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_right_after_onesig_HI[nbinssmearing - 1]);
         Double_t yMin_right_1 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_right_2 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_right_1 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_right_2 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_twosig_left_1 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_left_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMin_twosig_left_2 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_left_after_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_left_1 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_left_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_left_2 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_left_after_twosig_HI[nbinssmearing - 1]);
         Double_t yMin_twosig_left_1 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_twosig_left_2 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_twosig_left_1 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_twosig_left_2 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_twosig_right_1 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_right_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMin_twosig_right_2 = h_chisquare[cent]->GetXaxis()->GetBinLowEdge(contour_x_right_after_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_right_1 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_right_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_right_2 = h_chisquare[cent]->GetXaxis()->GetBinUpEdge(contour_x_right_after_twosig_HI[nbinssmearing - 1]);
         Double_t yMin_twosig_right_1 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_twosig_right_2 = h_chisquare[cent]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_twosig_right_1 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_twosig_right_2 = h_chisquare[cent]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         TBox *box_left_1 = new TBox(xMin_left_1, yMin_left_1, xMax_left_1, yMax_left_1);
         box_left_1->SetLineColor(kGreen); box_left_1->SetLineWidth(5); box_left_1->SetFillStyle(0); box_left_1->Draw("same");
         TBox *box_left_2 = new TBox(xMin_left_2, yMin_left_2, xMax_left_2, yMax_left_2);
         box_left_2->SetLineColor(kGreen); box_left_2->SetLineWidth(5); box_left_2->SetFillStyle(0); box_left_2->Draw("same");

         TBox *box_right_1 = new TBox(xMin_right_1, yMin_right_1, xMax_right_1, yMax_right_1);
         box_right_1->SetLineColor(kOrange); box_right_1->SetLineWidth(5); box_right_1->SetFillStyle(0); box_right_1->Draw("same");
         TBox *box_right_2 = new TBox(xMin_right_2, yMin_right_2, xMax_right_2, yMax_right_2);
         box_right_2->SetLineColor(kOrange); box_right_2->SetLineWidth(5); box_right_2->SetFillStyle(0); box_right_2->Draw("same");

         TBox *box_twosig_left_1 = new TBox(xMin_twosig_left_1, yMin_twosig_left_1, xMax_twosig_left_1, yMax_twosig_left_1);
         box_twosig_left_1->SetLineColor(kMagenta); box_twosig_left_1->SetLineWidth(5); box_twosig_left_1->SetFillStyle(0); box_twosig_left_1->Draw("same");
         TBox *box_twosig_left_2 = new TBox(xMin_twosig_left_2, yMin_twosig_left_2, xMax_twosig_left_2, yMax_twosig_left_2);
         box_twosig_left_2->SetLineColor(kMagenta); box_twosig_left_2->SetLineWidth(5); box_twosig_left_2->SetFillStyle(0); box_twosig_left_2->Draw("same");

         TBox *box_twosig_right_1 = new TBox(xMin_twosig_right_1, yMin_twosig_right_1, xMax_twosig_right_1, yMax_twosig_right_1);
         box_twosig_right_1->SetLineColor(kCyan); box_twosig_right_1->SetLineWidth(5); box_twosig_right_1->SetFillStyle(0); box_twosig_right_1->Draw("same");
         TBox *box_twosig_right_2 = new TBox(xMin_twosig_right_2, yMin_twosig_right_2, xMax_twosig_right_2, yMax_twosig_right_2);
         box_twosig_right_2->SetLineColor(kCyan); box_twosig_right_2->SetLineWidth(5); box_twosig_right_2->SetFillStyle(0); box_twosig_right_2->Draw("same");
      }

      double x_cross = 0;
      double y_cross = 0;

      TBox *box1 = new TBox(xMin, yMin, xMax, yMax);
      box1->SetLineColor(kRed); box1->SetLineWidth(4); box1->SetFillStyle(0);
      box1->Draw("same");

      // Zoom-in pad (only when zoom-in templates were loaded).
      Double_t xCenter_zoomin = 0.0, yCenter_zoomin = 0.0;
      if (has_zoomin) {
         c_2d_chisquare_ndf_zoomin[cent]->cd();
         gStyle->SetPalette(kRainBow);
         h_chisquare_zoomin[cent]->SetTitle(Form(chi2_title, this->cenlowlimit[cent], this->cenhighlimit[cent]));
         h_chisquare_zoomin[cent]->SetTitleFont(42);
         h_chisquare_zoomin[cent]->Draw("COLZ");
         h_chisquare_zoomin[cent]->GetXaxis()->SetNdivisions(21, 0, 0);
         h_chisquare_zoomin[cent]->GetYaxis()->SetNdivisions(21, 0, 0);
         h_chisquare_zoomin[cent]->GetXaxis()->SetLabelSize(0.02);
         h_chisquare_zoomin[cent]->GetYaxis()->SetLabelSize(0.02);
         h_chisquare_zoomin[cent]->GetXaxis()->SetTitle("Mass Shifted Amount (GeV)");
         h_chisquare_zoomin[cent]->GetYaxis()->SetTitle("Width Shifted Amount (GeV)");

         for (int j = 1; j <= nbins_mass_shift; j++) {
            for (int k = 1; k <= nbins_smear; k++) {
               double xlow = h_chisquare_zoomin[cent]->GetXaxis()->GetBinLowEdge(k);
               double xup  = h_chisquare_zoomin[cent]->GetXaxis()->GetBinUpEdge(k);
               double ylow = h_chisquare_zoomin[cent]->GetYaxis()->GetBinLowEdge(j);
               double yup  = h_chisquare_zoomin[cent]->GetYaxis()->GetBinUpEdge(j);
               TBox *box = new TBox(xlow, ylow, xup, yup);
               box->SetFillStyle(0); box->SetLineColor(kBlack); box->SetLineWidth(1);
               box->Draw("same");
            }
         }

         Int_t minBinX_zoomin = -1, minBinY_zoomin = -1;
         Double_t minContent_zoomin = h_chisquare_zoomin[cent]->GetMaximum();
         for (Int_t binX = 1; binX <= h_chisquare_zoomin[cent]->GetNbinsX(); ++binX) {
            for (Int_t binY = 1; binY <= h_chisquare_zoomin[cent]->GetNbinsY(); ++binY) {
               Double_t content = h_chisquare_zoomin[cent]->GetBinContent(binX, binY);
               if (content < minContent_zoomin) {
                  minContent_zoomin = content;
                  minBinX_zoomin = binX;
                  minBinY_zoomin = binY;
               }
            }
         }

         Double_t xMin_zoomin = h_chisquare_zoomin[cent]->GetXaxis()->GetBinLowEdge(minBinX_zoomin);
         Double_t xMax_zoomin = h_chisquare_zoomin[cent]->GetXaxis()->GetBinUpEdge(minBinX_zoomin);
         Double_t yMin_zoomin = h_chisquare_zoomin[cent]->GetYaxis()->GetBinLowEdge(minBinY_zoomin);
         Double_t yMax_zoomin = h_chisquare_zoomin[cent]->GetYaxis()->GetBinUpEdge(minBinY_zoomin);
         xCenter_zoomin = h_chisquare_zoomin[cent]->GetXaxis()->GetBinCenter(minBinX_zoomin);
         yCenter_zoomin = h_chisquare_zoomin[cent]->GetYaxis()->GetBinCenter(minBinY_zoomin);

         if (version == 2) {
            // Persist the best-fit template + local min for downstream stages.
            // Variant tags follow the original (PbPb_local_min_<variant>_cent_<n>).
            const char *vtag = nullptr;
            if (type == 1) vtag = "";
            else if (type == 2) vtag = "tnpU_";
            else if (type == 3) vtag = "tnpD_";
            else if (type == 4) vtag = "AcoUp_";
            else if (type == 5) vtag = "AcoDown_";
            else if (type == 6) vtag = "no_bk_";
            else if (type == 7) vtag = "massrange_";
            else if (type == 8) vtag = "HFup_";
            else if (type == 9) vtag = "HFdown_";

            if (vtag) {
               TFile *besttemplate = new TFile(besttemplate_path, "UPDATE");
               besttemplate->cd();
               if (type == 1 && minBinX_zoomin >= 1 && minBinY_zoomin >= 1
                   && h_mc_signal_zoomin_not_rebinned[minBinX_zoomin - 1][minBinY_zoomin - 1][cent]) {
                  // Nominal: also write the template histogram itself.
                  h_mc_signal_zoomin_not_rebinned[minBinX_zoomin - 1][minBinY_zoomin - 1][cent]->Write("", 2);
               }
               TVector2 *vec = new TVector2(xCenter_zoomin, yCenter_zoomin);
               vec->Write(Form("PbPb_local_min_%scent_%i", vtag, cent));
               besttemplate->Close();
               delete vec;
            }
         }
         std::cout << "Zoom in local min is " << xCenter_zoomin << " " << yCenter_zoomin << std::endl;

         TBox *box1_zoomin = new TBox(xMin_zoomin, yMin_zoomin, xMax_zoomin, yMax_zoomin);
         box1_zoomin->SetLineColor(kRed); box1_zoomin->SetLineWidth(4); box1_zoomin->SetFillStyle(0);
         box1_zoomin->Draw("same");
      } else {
         // No zoomin templates → use the coarse minimum as the best estimate.
         xCenter_zoomin = xCenter;
         yCenter_zoomin = yCenter;
      }

      // dMass/dWidth extraction (works in both modes — uses zoom-in center if
      // available, falls back to coarse center otherwise; the zoom-correction
      // term cancels in coarse-only mode since xCenter_zoomin == xCenter).
      if (cent == 0 || cent == 1 || cent == 2 || cent == 3) {
         dMass_HI[cent + 1]      = xCenter_zoomin;
         dWidth_HI[cent + 1]     = yCenter_zoomin;
         dMass_Err_HI[cent + 1]  = getuncertainty(h_chisquare[cent], 1, minBinX, minBinY);
         dWidth_Err_HI[cent + 1] = getuncertainty(h_chisquare[cent], 2, minBinX, minBinY);
         dMass_Err_HI[cent + 1]  += (xCenter_zoomin - xCenter);
         dWidth_Err_HI[cent + 1] += (yCenter_zoomin - yCenter);
         x_cross = dMass_Err_HI[cent + 1];
         y_cross = dWidth_Err_HI[cent + 1];
      }
      if (cent == 4) {
         dMass_HI[0]      = xCenter_zoomin;
         dWidth_HI[0]     = yCenter_zoomin;
         dMass_Err_HI[0]  = getuncertainty(h_chisquare[cent], 1, minBinX, minBinY);
         dWidth_Err_HI[0] = getuncertainty(h_chisquare[cent], 2, minBinX, minBinY);
         dMass_Err_HI[0]  += (xCenter_zoomin - xCenter);
         dWidth_Err_HI[0] += (yCenter_zoomin - yCenter);
         x_cross = dMass_Err_HI[0];
         y_cross = dWidth_Err_HI[0];
      }

      c_2d_chisquare_ndf[cent]->cd();
      // Cross-hair markers (left/right/top/bottom + center). Marker type 20.
      {
         TMarker *m;
         m = new TMarker(xCenter_zoomin - x_cross, yCenter_zoomin, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
         m = new TMarker(xCenter_zoomin + x_cross, yCenter_zoomin, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
         m = new TMarker(xCenter_zoomin, yCenter_zoomin - y_cross, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
         m = new TMarker(xCenter_zoomin, yCenter_zoomin + y_cross, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
         m = new TMarker(xCenter_zoomin, yCenter_zoomin, 20);           m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
      }

      TString chi2_out        = Form(chi2_saving_path,        this->cenlowlimit[cent], this->cenhighlimit[cent]);
      chi2helpers::ensureParentDir(chi2_out);
      c_2d_chisquare_ndf[cent]->SaveAs(chi2_out);
      if (has_zoomin) {
         TString chi2_out_zoomin = Form(chi2_saving_path_zoomin, this->cenlowlimit[cent], this->cenhighlimit[cent]);
         chi2helpers::ensureParentDir(chi2_out_zoomin);
         c_2d_chisquare_ndf_zoomin[cent]->SaveAs(chi2_out_zoomin);
      }

      // Data / best-template comparison.
      c_data_mc_raw[cent]->cd();
      c_data_mc_raw[cent]->SetTopMargin(0.06);
      c_data_mc_raw[cent]->SetLeftMargin(0.15);
      c_data_mc_raw[cent]->SetRightMargin(0.08);
      c_data_mc_raw[cent]->SetBottomMargin(0.13);
      c_data_mc_raw[cent]->SetTicks(1, 1);

      if (type != 6 && type != 1) {
         h_data_bksub[cent]->SetTitle(Form(data_mc_title, this->cenlowlimit[cent], this->cenhighlimit[cent]));
         h_data_bksub[cent]->SetMarkerColor(kRed);
         h_data_bksub[cent]->SetMarkerSize(1.5);
         h_data_bksub[cent]->SetMarkerStyle(kFullCircle);
         h_data_bksub[cent]->GetYaxis()->SetTitle("dN/dm");
         h_data_bksub[cent]->GetXaxis()->SetTitle("m_{u^{+}u^{-}} (GeV)");
         h_data_bksub[cent]->GetYaxis()->SetTitleFont(42);
         h_data_bksub[cent]->GetYaxis()->SetLabelFont(42);
         h_data_bksub[cent]->GetYaxis()->SetTitleSize(0.05);
         h_data_bksub[cent]->GetYaxis()->SetLabelSize(0.04);
         h_data_bksub[cent]->GetXaxis()->SetTitleFont(42);
         h_data_bksub[cent]->GetXaxis()->SetLabelFont(42);
         h_data_bksub[cent]->GetXaxis()->SetTitleSize(0.05);
         h_data_bksub[cent]->GetXaxis()->SetLabelSize(0.04);

         TH1D *temp_data = ConvertToDNdx(h_data_bksub[cent]);
         TH1D *temp_mc   = ConvertToDNdx(h_mc_signal[minBinX - 1][minBinY - 1][cent]);
         temp_data->Draw("P");
         temp_mc->SetMarkerColor(kGreen);
         temp_mc->SetMarkerStyle(kFullDotLarge);
         temp_mc->SetMarkerSize(1.5);
         temp_mc->Draw("P SAME");

         TPaveText *pt1 = new TPaveText(0.15, 0.7, 0.5, 0.8, "NDC");
         pt1->AddText("Red is data");
         pt1->AddText("Green is best template");
         pt1->SetTextSize(0.03);
         pt1->SetTextAlign(22);
         pt1->SetFillStyle(0);
         pt1->SetBorderSize(0);
         pt1->SetLineColor(0);
         pt1->SetTextColor(1);
         pt1->Draw();
      } else if (type == 6) {
         h_data[cent]->SetTitle(Form(data_mc_title, this->cenlowlimit[cent], this->cenhighlimit[cent]));
         h_data[cent]->SetMarkerColor(kRed);
         h_data[cent]->SetMarkerSize(1.5);
         h_data[cent]->SetMarkerStyle(kFullCircle);
         h_data[cent]->GetYaxis()->SetTitle("dN/dm");
         h_data[cent]->GetXaxis()->SetTitle("m_{u^{+}u^{-}} (GeV)");
         h_data[cent]->GetYaxis()->SetTitleFont(42);
         h_data[cent]->GetYaxis()->SetLabelFont(42);
         h_data[cent]->GetYaxis()->SetTitleSize(0.05);
         h_data[cent]->GetYaxis()->SetLabelSize(0.04);
         h_data[cent]->GetXaxis()->SetTitleFont(42);
         h_data[cent]->GetXaxis()->SetLabelFont(42);
         h_data[cent]->GetXaxis()->SetTitleSize(0.05);
         h_data[cent]->GetXaxis()->SetLabelSize(0.04);

         TH1D *temp_data = ConvertToDNdx(h_data[cent]);
         TH1D *temp_mc   = ConvertToDNdx(h_mc_signal[minBinX - 1][minBinY - 1][cent]);
         temp_data->Draw("P");
         temp_mc->SetMarkerColor(kGreen);
         temp_mc->SetMarkerStyle(kFullDotLarge);
         temp_mc->SetMarkerSize(1.5);
         temp_mc->Draw("P SAME");

         TPaveText *pt1 = new TPaveText(0.15, 0.7, 0.5, 0.8, "NDC");
         pt1->AddText("Red is data");
         pt1->AddText("Green is best template");
         pt1->SetTextSize(0.03);
         pt1->SetTextAlign(22);
         pt1->SetFillStyle(0);
         pt1->SetBorderSize(0);
         pt1->SetLineColor(0);
         pt1->SetTextColor(1);
         pt1->Draw();
      } else if (type == 1) {
         // Nominal: also overlay the pre-pT-reweight ("vacuum") template
         // from the migrated PbPb output, with a data/template ratio pad.
         TFile *f_temp_signal = chi2helpers::openOrWarn(PP_PBPB_OUTPUT_DIR + "mc_signal.root",
                                                       "plottingandformatting f_temp_signal");
         h_data_bksub_not_rebinned[cent]->Rebin(4);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->Rebin(4);

         TH1D *vaccum_plot = chi2helpers::getOrWarn<TH1D>(f_temp_signal, Form("FA_nominal_%i", cent),
                                                          "plottingandformatting vaccum_plot");
         if (vaccum_plot) {
            this->areanormalize(vaccum_plot);
            vaccum_plot->Rebin(4);
         }

         // Vacuum-template overlay disabled for now — this removes it from BOTH the
         // top pad and the ratio pad, since every vacuum draw is gated behind
         // `if (vaccum_plot)` / `if (spline)`. To re-enable, comment out the next line.
         vaccum_plot = nullptr;

         TH1D *h_ratio        = (TH1D *)h_data_bksub_not_rebinned[cent]->Clone("h_ratio");
         TH1D *h_ratio_vaccum = (TH1D *)h_data_bksub_not_rebinned[cent]->Clone("h_ratio_vaccum");

         double tmargin = gPad->GetTopMargin();
         double bmargin = gPad->GetBottomMargin();
         double lmargin = gPad->GetLeftMargin();
         double rmargin = gPad->GetRightMargin();
         (void)bmargin;

         TPad *pad1 = new TPad("pad1", "Top pad", 0, 0.25, 1, 1.0);
         pad1->SetTopMargin(tmargin);
         pad1->SetBottomMargin(0.02);
         pad1->SetLeftMargin(lmargin);
         pad1->SetRightMargin(rmargin);
         pad1->SetFrameLineWidth(3);
         pad1->SetTicks(1, 1);
         pad1->SetLogy();
         pad1->Draw();
         pad1->cd();

         h_data_bksub_not_rebinned[cent]->SetTitleFont(62);
         h_data_bksub_not_rebinned[cent]->SetMarkerColor(kBlack);
         h_data_bksub_not_rebinned[cent]->SetMarkerSize(1);
         h_data_bksub_not_rebinned[cent]->SetMarkerStyle(kFullCircle);
         h_data_bksub_not_rebinned[cent]->GetYaxis()->SetTitle("Normalized Counts");
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetTitle("");
         h_data_bksub_not_rebinned[cent]->GetYaxis()->SetTitleFont(42);
         h_data_bksub_not_rebinned[cent]->GetYaxis()->SetLabelFont(42);
         h_data_bksub_not_rebinned[cent]->GetYaxis()->SetTitleSize(0.05);
         h_data_bksub_not_rebinned[cent]->GetYaxis()->SetLabelSize(0.04);
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetTitleFont(42);
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetLabelFont(42);
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetTitleSize(0.05);
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetLabelSize(0.04);
         h_data_bksub_not_rebinned[cent]->SetLineWidth(1);
         h_data_bksub_not_rebinned[cent]->GetXaxis()->SetLabelSize(0);

         h_data_bksub_not_rebinned[cent]->Draw("P");

         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetMarkerColor(kBlue + 1);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetMarkerStyle(kFullCircle);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetMarkerSize(0);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetFillColor(kBlue + 1);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetFillStyle(3004);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetLineWidth(1);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->SetLineColor(kBlue + 1);
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->Draw("HIST SAME");

         if (vaccum_plot) {
            std::cout << "For vaccum, the chi2 value is "
                      << myownfunctionchi2(h_data_bksub_not_rebinned[cent], vaccum_plot) << std::endl;
         }
         std::cout << "For best template, the chi2 value is "
                   << myownfunctionchi2(h_data_bksub_not_rebinned[cent], h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]) << std::endl;

         TSpline3 *spline = nullptr;
         if (vaccum_plot) {
            const int nBins = vaccum_plot->GetNbinsX();
            std::vector<double> x, y;
            for (int i = 1; i <= nBins; i++) {
               x.push_back(vaccum_plot->GetBinCenter(i));
               y.push_back(vaccum_plot->GetBinContent(i));
            }
            spline = new TSpline3("spline", x.data(), y.data(), nBins, "b1e1", 0, 0);
            spline->SetLineWidth(2);
            spline->SetLineColor(kRed + 1);
         }

         TLegend *leg = new TLegend(0.6, 0.7, 0.9, 0.85);
         leg->SetBorderSize(0);
         leg->SetFillStyle(0);
         leg->SetTextSize(0.032);
         leg->SetTextFont(42);
         leg->AddEntry(h_data_bksub_not_rebinned[cent], "Data (background subtracted)", "P");
         leg->AddEntry(h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent], "Best fit template", "F");
         if (spline) leg->AddEntry(spline, "Vacuum template", "l");
         leg->Draw();

         if (spline) {
            spline->SetNpx(1000);
            spline->Draw("C SAME");
         }
         h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]->Draw("HIST SAME");
         h_data_bksub_not_rebinned[cent]->Draw("P SAME");

         // --- caption: centrality bin + best-fit (minimum-chi2) shift point ---
         // msMin/wsMin are the bin centers of the chi2 minimum (minBinX/minBinY) —
         // i.e. the mass- and width-shift of the overlaid best-fit template.
         const double msMin = h_chisquare[cent]->GetXaxis()->GetBinCenter(minBinX);
         const double wsMin = h_chisquare[cent]->GetYaxis()->GetBinCenter(minBinY);
         // Stat uncertainty (Δχ²=2.3 crossing) from the same coarse map, so it
         // matches the best-fit values above.
         const double msErr = getuncertainty(h_chisquare[cent], 1, minBinX, minBinY);
         const double wsErr = getuncertainty(h_chisquare[cent], 2, minBinX, minBinY);

         TLatex capt;
         capt.SetNDC();
         capt.SetTextFont(42);
         capt.SetTextAlign(13); // left / top
         capt.SetTextSize(0.036);
         capt.DrawLatex(0.18, 0.7450, Form("PbPb %.0f-%.0f%%", this->cenlowlimit[cent], this->cenhighlimit[cent]));
         capt.SetTextSize(0.032);
         if (cent == 4)
         {
            capt.DrawLatex(0.18, 0.705, Form("m_{shift}: %.3f #pm %.3f GeV", msMin, 0.0218766));
            capt.DrawLatex(0.18, 0.665, Form("#Gamma_{shift}: %.3f #pm %.3f GeV", wsMin, 0.0382142));
         }
         else
         {
            capt.DrawLatex(0.18, 0.705, Form("Best-fit mass shift: %.3f #pm %.3f GeV", msMin, msErr));
            capt.DrawLatex(0.18, 0.665, Form("Best-fit width shift: %.3f #pm %.3f GeV", wsMin, wsErr));
         }

         CMS_lumi(pad1, 13, 10);

         c_data_mc_raw[cent]->cd();
         c_data_mc_raw[cent]->SetBottomMargin(0.01);
         TPad *pad2 = new TPad("pad2", "Ratio pad", 0, 0.02, 1, 0.25);
         pad2->SetTopMargin(0.03);
         pad2->SetBottomMargin(0.35);
         pad2->SetLeftMargin(lmargin);
         pad2->SetRightMargin(rmargin);
         pad2->SetFrameLineWidth(3);
         pad2->Draw();
         pad2->cd();

         h_ratio->Divide(h_mc_signal_not_rebinned[minBinX - 1][minBinY - 1][cent]);
         if (vaccum_plot) h_ratio_vaccum->Divide(vaccum_plot);

         h_ratio->SetTitle("");
         h_ratio->GetYaxis()->SetTitle("Data / Template");
         h_ratio->GetXaxis()->SetTitle("m_{#mu^{+}#mu^{-}} (GeV)");
         h_ratio->GetYaxis()->SetTitleFont(42);
         h_ratio->GetYaxis()->SetLabelFont(42);
         h_ratio->GetYaxis()->SetTitleSize(0.1);
         h_ratio->GetYaxis()->SetLabelSize(0.1);
         h_ratio->GetXaxis()->SetTitleFont(42);
         h_ratio->GetXaxis()->SetLabelFont(42);
         h_ratio->GetXaxis()->SetTitleSize(0.15);
         h_ratio->GetXaxis()->SetLabelSize(0.15);
         h_ratio->SetLineWidth(1);
         h_ratio->GetYaxis()->SetTitleOffset(0.4);

         h_ratio_vaccum->SetLineColor(kRed);
         h_ratio_vaccum->SetMarkerColor(kRed);
         h_ratio_vaccum->SetMarkerStyle(kFullCircle);
         h_ratio_vaccum->SetMarkerSize(1);
         h_ratio->SetLineColor(kBlue);
         h_ratio->SetMarkerStyle(kFullCircle);
         h_ratio->SetMarkerSize(1);
         h_ratio->SetMarkerColor(kBlue);
         h_ratio->SetMinimum(0.5);
         h_ratio->SetMaximum(1.5);
         h_ratio->Draw("P");
         if (vaccum_plot) h_ratio_vaccum->Draw("P SAME");

         TLine *line = new TLine(h_ratio->GetXaxis()->GetXmin(), 1.0,
                                 h_ratio->GetXaxis()->GetXmax(), 1.0);
         line->SetLineStyle(2);
         line->Draw("SAME");
      
      // Also persist the whole canvas to a shareable ROOT file (one key per
      // centrality), so it can be reopened/edited interactively by others.
      {
         TDirectory *prevDir = gDirectory;
         TString canvas_root_out = PP_CHI2_DIR + "data_mc_canvases.root";
         chi2helpers::ensureParentDir(canvas_root_out);
         TFile *fcanv = TFile::Open(canvas_root_out, "UPDATE");
         if (fcanv && !fcanv->IsZombie()) {
            c_data_mc_raw[cent]->Write(Form("c_data_mc_cent_%.0f_%.0f",
                                            this->cenlowlimit[cent], this->cenhighlimit[cent]),
                                       TObject::kOverwrite);
            fcanv->Close();
            delete fcanv;
         }
         if (prevDir) prevDir->cd();
      }

      }
      std::cout << "Finished drawing" << std::endl;

      TString data_mc_out = Form(data_mc_saving_path, this->cenlowlimit[cent], this->cenhighlimit[cent]);
      chi2helpers::ensureParentDir(data_mc_out);
      c_data_mc_raw[cent]->SaveAs(data_mc_out);

      // Data vs data-bksub overlay.
      c_data_data_bk[cent]->cd();
      c_data_data_bk[cent]->SetLogy();
      h_data[cent]->SetTitle(Form(data_data_title, this->cenlowlimit[cent], this->cenhighlimit[cent]));
      h_data[cent]->SetMarkerColor(kRed);
      h_data[cent]->SetMarkerStyle(kFullCircle);
      h_data[cent]->Draw("P");
      h_data[cent]->Draw("TEXT SAME");
      h_data_bksub[cent]->SetMarkerColor(kGreen);
      h_data_bksub[cent]->SetMarkerStyle(kFullDotLarge);
      h_data_bksub[cent]->Draw("P SAME");
      h_mc_bk[cent]->SetMarkerColor(kBlue);

      TPaveText *pt = new TPaveText(0.1, 0.8, 0.5, 0.9, "NDC");
      pt->AddText("Red is data, green is data - bk, blue is bk");
      pt->SetTextSize(0.04);
      pt->SetTextAlign(22);
      pt->Draw();

      TString data_data_out = Form(data_data_saving_path, this->cenlowlimit[cent], this->cenhighlimit[cent]);
      chi2helpers::ensureParentDir(data_data_out);
      c_data_data_bk[cent]->SaveAs(data_data_out);
   }

   // Aggregate dM / dWidth TGraphs into the version-keyed summary file.
   TString savingrootfilename = PP_CHI2_DIR + Form("All_plots_version_%d.root", version);
   chi2helpers::ensureParentDir(savingrootfilename);
   TFile *temp = new TFile(savingrootfilename, "UPDATE");
   temp->cd();

   g_HI_dmass  = new TGraphErrors(5, xposition_HI, dMass_HI,  xposition_err_HI, dMass_Err_HI);
   g_HI_dwidth = new TGraphErrors(5, xposition_HI, dWidth_HI, xposition_err_HI, dWidth_Err_HI);

   const char *gM = nullptr;
   const char *gW = nullptr;
   if (type == 1) { gM = "HI_dM_chi2_raw_nominal";           gW = "HI_dWidth_chi2_raw_nominal"; }
   if (type == 2) { gM = "HI_dM_chi2_raw_tnpU";              gW = "HI_dWidth_chi2_raw_tnpU"; }
   if (type == 3) { gM = "HI_dM_chi2_raw_tnpD";              gW = "HI_dWidth_chi2_raw_tnpD"; }
   if (type == 4) { gM = "HI_dM_chi2_raw_acoup";             gW = "HI_dWidth_chi2_raw_acoup"; }
   if (type == 5) { gM = "HI_dM_chi2_raw_acodown";           gW = "HI_dWidth_chi2_raw_acodown"; }
   if (type == 6) { gM = "HI_dM_chi2_raw_nominal_no_bk";     gW = "HI_dWidth_chi2_raw_nominal_no_bk"; }
   if (type == 7) { gM = "HI_dM_chi2_raw_nominal_mass_range"; gW = "HI_dWidth_chi2_raw_nominal_mass_range"; }
   if (type == 8) { gM = "HI_dM_chi2_raw_HF_up";             gW = "HI_dWidth_chi2_raw_HF_up"; }
   if (type == 9) { gM = "HI_dM_chi2_raw_HF_down";           gW = "HI_dWidth_chi2_raw_HF_down"; }
   if (gM) { g_HI_dmass->Write(gM, 2); g_HI_dwidth->Write(gW, 2); }

   temp->Close();
}

// =============================================================================
// Plotting + canvas formatting (pp).
// -----------------------------------------------------------------------------
// Same output convention as plottingandformatting(), but under
//   PP_CHI2_DIR + "pp/version_<v>/..."
// (instead of the PbPb subtree). The variant index goes up to 8 here
// (pp adds 1D_pT; HF_up/down are PbPb-only).
// =============================================================================
void chisquaretest::plottingandformattingpp(int type, int version)
{
   TString chi2_title;
   TString chi2_saving_path;
   TString chi2_saving_path_zoomin;
   TString data_mc_title;
   TString data_data_title;
   TString data_mc_saving_path;
   TString data_data_saving_path;
   TString contour_saving_path;
   TString prefix;

   // type 1 = nominal, 2 = tnpU, 3 = tnpD, 4 = AcoUp, 5 = AcoDown,
   // 6 = Nominal_no_bk, 7 = mass_range, 8 = 1D_pT.
   prefix = PP_CHI2_DIR + Form("pp/version_%d", version);

   if (type == 1) {
      chi2_title = "pp, |#eta| < 2.4, Nominal, Period: (%i)";
      data_mc_title = "WholeAcceptance, Nominal, Period: (%i)";
      data_data_title = "Raw_Nominal_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal/Raw_Nominal_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal/Raw_Nominal_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal/Raw_Nominal_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Nominal_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Nominal_%i.png";
   }
   if (type == 2) {
      chi2_title = "pp, |#eta| < 2.4, tnpU, Period: (%i)";
      data_mc_title = "WholeAcceptance, tnpU, Period: (%i)";
      data_data_title = "Raw_tnpU_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/tnpU/Raw_tnpU_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/tnpU/Raw_tnpU_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/tnpU/Raw_tnpU_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_tnpU_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_tnpU_%i.png";
   }
   if (type == 3) {
      chi2_title = "pp, |#eta| < 2.4, tnpD, Period: (%i)";
      data_mc_title = "WholeAcceptance, tnpD, Period: (%i)";
      data_data_title = "Raw_tnpD_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/tnpD/Raw_tnpD_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/tnpD/Raw_tnpD_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/tnpD/Raw_tnpD_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_tnpD_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_tnpD_%i.png";
   }
   if (type == 4) {
      chi2_title = "pp, |#eta| < 2.4, Acoup, Period: (%i)";
      data_mc_title = "WholeAcceptance, Acoup, Period: (%i)";
      data_data_title = "Raw_Acoup_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Acoup/Raw_Acoup_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Acoup/Raw_Acoup_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Acoup/Raw_Acoup_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Acoup_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Acoup_%i.png";
   }
   if (type == 5) {
      chi2_title = "pp, |#eta| < 2.4, Acodown, Period: (%i)";
      data_mc_title = "WholeAcceptance, Acodown, Period: (%i)";
      data_data_title = "Raw_Acodown_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Acodown/Raw_Acodown_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Acodown/Raw_Acodown_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Acodown/Raw_Acodown_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_Acodown_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_Acodown_%i.png";
   }
   if (type == 6) {
      chi2_title = "pp, |#eta| < 2.4, Nominal no bk, Period: (%i)";
      data_mc_title = "|#eta| < 2.4, Nominal no bk, Period: (%i)";
      data_data_title = "Raw_Nominal_no_bk_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal_no_bk/Raw_nominal_no_bk_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal_no_bk/Raw_nominal_no_bk_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal_no_bk/Raw_nominal_no_bk_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_nominal_no_bk_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_nominal_no_bk_%i.png";
   }
   if (type == 7) {
      chi2_title = "pp, |#eta| < 2.4, Nominal mass range, Period: (%i)";
      data_mc_title = "|#eta| < 2.4, Nominal mass range, Period: (%i)";
      data_data_title = "Raw_Nominal_mass_range_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal_mass_range/Raw_nominal_mass_range_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal_mass_range/Raw_nominal_mass_range_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal_mass_range/Raw_nominal_mass_range_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_nominal_mass_range_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_nominal_mass_range_%i.png";
   }
   if (type == 8) {
      chi2_title = "pp, |#eta| < 2.4, Nominal 1D pT, Period: (%i)";
      data_mc_title = "|#eta| < 2.4, Nominal 1D pT, Period: (%i)";
      data_data_title = "Raw_Nominal_1D_pT_%i";
      chi2_saving_path        = prefix + "/chi2plots/raw/Nominal_1D_pT/Raw_nominal_1D_pT_%i.png";
      chi2_saving_path_zoomin = prefix + "/chi2plots/raw/Nominal_1D_pT/Raw_nominal_1D_pT_zoomin.png";
      data_mc_saving_path     = prefix + "/datamc/raw/Nominal_1D_pT/Raw_nominal_1D_pT_%i.png";
      data_data_saving_path   = prefix + "/datadata/raw/Raw_nominal_1D_pT_%i.png";
      contour_saving_path     = prefix + "/contour/raw/raw_nominal_1D_pT_%i.png";
   }

   const TString contourfile_path  = PP_CHI2_DIR + "contourrootfile/everything.root";
   const TString besttemplate_path = PP_CHI2_DIR + "bestfittemplaterootfile/template.root";
   chi2helpers::ensureParentDir(contourfile_path);
   chi2helpers::ensureParentDir(besttemplate_path);

   // First-pass guard. When walkthrough stage 10 (run_chi2(firsttime=1)) runs
   // before the zoomin templates exist, the constructor's openOrWarn leaves
   // mcfile_zoomin == nullptr. In that mode the runperiod=22 zoom-in branch
   // would dereference uninitialized h_chisquare_pp_zoomin / null
   // h_mc_signal_pp_zoomin — so we fall back to the coarse path for
   // runperiod=22 too. (Stage 14 reruns with full zoomin templates and
   // produces the proper zoom-in results.)
   const bool has_zoomin = (mcfile_zoomin != nullptr);
   if (!has_zoomin) {
      std::cout << "[plottingandformattingpp] first-pass mode (no zoomin templates loaded) — "
                   "runperiod=22 zoom-in branch skipped; dMass/dWidth fall back to the coarse min."
                << std::endl;
   }

   for (int runperiod = 0; runperiod < 23; runperiod++) {
      // Per-runperiod χ²/ndf plot.
      c_2d_chisquare_ndf_pp[runperiod]->cd();
      gStyle->SetPalette(kRainBow);
      h_chisquare_pp[runperiod]->SetTitle(Form(chi2_title, runperiod));
      h_chisquare_pp[runperiod]->SetTitleFont(42);
      h_chisquare_pp[runperiod]->Draw("COLZ");
      h_chisquare_pp[runperiod]->GetXaxis()->SetNdivisions(21, 0, 0);
      h_chisquare_pp[runperiod]->GetYaxis()->SetNdivisions(21, 0, 0);
      h_chisquare_pp[runperiod]->GetXaxis()->SetLabelSize(0.02);
      h_chisquare_pp[runperiod]->GetYaxis()->SetLabelSize(0.02);
      h_chisquare_pp[runperiod]->GetXaxis()->SetTitle("Mass Shifted Amount (GeV)");
      h_chisquare_pp[runperiod]->GetYaxis()->SetTitle("Width Smeared Amount (GeV)");

      for (int j = 1; j <= nbins_mass_shift; j++) {
         for (int k = 1; k <= nbins_smear; k++) {
            double xlow = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(k);
            double xup  = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(k);
            double ylow = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(j);
            double yup  = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(j);
            TBox *box = new TBox(xlow, ylow, xup, yup);
            box->SetFillStyle(0); box->SetLineColor(kBlack); box->SetLineWidth(1);
            box->Draw("same");
         }
      }

      Int_t minBinX = -1, minBinY = -1;
      Double_t minContent = h_chisquare_pp[runperiod]->GetMaximum();
      for (Int_t binX = 1; binX <= h_chisquare_pp[runperiod]->GetNbinsX(); ++binX) {
         for (Int_t binY = 1; binY <= h_chisquare_pp[runperiod]->GetNbinsY(); ++binY) {
            Double_t content = h_chisquare_pp[runperiod]->GetBinContent(binX, binY);
            if (content < minContent) {
               minContent = content;
               minBinX = binX;
               minBinY = binY;
            }
         }
      }

      this->saveChi2Region(h_chisquare_pp[runperiod], minBinX, minBinY, type, runperiod, 3, true, version);
      this->getcontour(h_chisquare_pp[runperiod], 2, minBinX, minBinY, minContent,
                       contour_x_left_onesig_HI, contour_x_right_onesig_HI);

      g_HI_contour_1sig_left  = new TGraph(nbins_smear, contour_x_left_weighted_onesig,  contour_y_HI[4]);
      g_HI_contour_1sig_right = new TGraph(nbins_smear, contour_x_right_weighted_onesig, contour_y_HI[4]);
      g_HI_contour_2sig_left  = new TGraph(nbins_smear, contour_x_left_weighted_twosig,  contour_y_HI[4]);
      g_HI_contour_2sig_right = new TGraph(nbins_smear, contour_x_right_weighted_twosig, contour_y_HI[4]);

      TString T_contour_saving_path = Form(contour_saving_path, runperiod);
      TString T_chi2_title          = Form(chi2_title,          runperiod);
      chi2helpers::ensureParentDir(T_contour_saving_path);

      TFile *contourfile = new TFile(contourfile_path, "UPDATE");
      this->drawcontour(g_HI_contour_1sig_left, g_HI_contour_1sig_right,
                        g_HI_contour_2sig_left, g_HI_contour_2sig_right,
                        runperiod, true, T_chi2_title, T_contour_saving_path, type, contourfile);

      Double_t xMin = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(minBinX);
      Double_t xMax = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(minBinX);
      Double_t yMin = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(minBinY);
      Double_t yMax = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(minBinY);
      Double_t xCenter = h_chisquare_pp[runperiod]->GetXaxis()->GetBinCenter(minBinX);
      Double_t yCenter = h_chisquare_pp[runperiod]->GetYaxis()->GetBinCenter(minBinY);

      for (int nbinssmearing = 1; nbinssmearing <= nbins_smear; ++nbinssmearing) {
         c_2d_chisquare_ndf_pp[runperiod]->cd();

         Double_t xMin_left_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_left_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMin_left_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_left_after_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_left_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_left_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_left_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_left_after_onesig_HI[nbinssmearing - 1]);
         Double_t yMin_left_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_left_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_left_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_left_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_right_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_right_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMin_right_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_right_after_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_right_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_right_before_onesig_HI[nbinssmearing - 1]);
         Double_t xMax_right_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_right_after_onesig_HI[nbinssmearing - 1]);
         Double_t yMin_right_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_right_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_right_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_right_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_twosig_left_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_left_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMin_twosig_left_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_left_after_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_left_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_left_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_left_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_left_after_twosig_HI[nbinssmearing - 1]);
         Double_t yMin_twosig_left_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_twosig_left_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_twosig_left_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_twosig_left_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         Double_t xMin_twosig_right_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_right_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMin_twosig_right_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinLowEdge(contour_x_right_after_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_right_1 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_right_before_twosig_HI[nbinssmearing - 1]);
         Double_t xMax_twosig_right_2 = h_chisquare_pp[runperiod]->GetXaxis()->GetBinUpEdge(contour_x_right_after_twosig_HI[nbinssmearing - 1]);
         Double_t yMin_twosig_right_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMin_twosig_right_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinLowEdge(nbinssmearing);
         Double_t yMax_twosig_right_1 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);
         Double_t yMax_twosig_right_2 = h_chisquare_pp[runperiod]->GetYaxis()->GetBinUpEdge(nbinssmearing);

         TBox *box_left_1  = new TBox(xMin_left_1,  yMin_left_1,  xMax_left_1,  yMax_left_1);
         box_left_1->SetLineColor(kGreen);  box_left_1->SetLineWidth(4); box_left_1->SetFillStyle(0); box_left_1->Draw("same");
         TBox *box_left_2  = new TBox(xMin_left_2,  yMin_left_2,  xMax_left_2,  yMax_left_2);
         box_left_2->SetLineColor(kGreen);  box_left_2->SetLineWidth(4); box_left_2->SetFillStyle(0); box_left_2->Draw("same");
         TBox *box_right_1 = new TBox(xMin_right_1, yMin_right_1, xMax_right_1, yMax_right_1);
         box_right_1->SetLineColor(kOrange); box_right_1->SetLineWidth(4); box_right_1->SetFillStyle(0); box_right_1->Draw("same");
         TBox *box_right_2 = new TBox(xMin_right_2, yMin_right_2, xMax_right_2, yMax_right_2);
         box_right_2->SetLineColor(kOrange); box_right_2->SetLineWidth(4); box_right_2->SetFillStyle(0); box_right_2->Draw("same");

         TBox *box_twosig_left_1  = new TBox(xMin_twosig_left_1,  yMin_twosig_left_1,  xMax_twosig_left_1,  yMax_twosig_left_1);
         box_twosig_left_1->SetLineColor(kMagenta);  box_twosig_left_1->SetLineWidth(4); box_twosig_left_1->SetFillStyle(0); box_twosig_left_1->Draw("same");
         TBox *box_twosig_left_2  = new TBox(xMin_twosig_left_2,  yMin_twosig_left_2,  xMax_twosig_left_2,  yMax_twosig_left_2);
         box_twosig_left_2->SetLineColor(kMagenta);  box_twosig_left_2->SetLineWidth(4); box_twosig_left_2->SetFillStyle(0); box_twosig_left_2->Draw("same");
         TBox *box_twosig_right_1 = new TBox(xMin_twosig_right_1, yMin_twosig_right_1, xMax_twosig_right_1, yMax_twosig_right_1);
         box_twosig_right_1->SetLineColor(kCyan); box_twosig_right_1->SetLineWidth(4); box_twosig_right_1->SetFillStyle(0); box_twosig_right_1->Draw("same");
         TBox *box_twosig_right_2 = new TBox(xMin_twosig_right_2, yMin_twosig_right_2, xMax_twosig_right_2, yMax_twosig_right_2);
         box_twosig_right_2->SetLineColor(kCyan); box_twosig_right_2->SetLineWidth(4); box_twosig_right_2->SetFillStyle(0); box_twosig_right_2->Draw("same");
      }

      double x_cross = 0;
      double y_cross = 0;

      TBox *box1 = new TBox(xMin, yMin, xMax, yMax);
      box1->SetLineColor(kRed); box1->SetLineWidth(4); box1->SetFillStyle(0);
      box1->Draw("same");

      if (runperiod == 22 && has_zoomin) {
         // Inclusive period: walk the zoom-in grid too.
         c_2d_chisquare_ndf_pp_zoomin->cd();
         gStyle->SetPalette(kRainBow);
         h_chisquare_pp_zoomin->SetTitle(Form(chi2_title, runperiod));
         h_chisquare_pp_zoomin->SetTitleFont(42);
         h_chisquare_pp_zoomin->Draw("COLZ");
         h_chisquare_pp_zoomin->GetXaxis()->SetNdivisions(21, 0, 0);
         h_chisquare_pp_zoomin->GetYaxis()->SetNdivisions(21, 0, 0);
         h_chisquare_pp_zoomin->GetXaxis()->SetLabelSize(0.02);
         h_chisquare_pp_zoomin->GetYaxis()->SetLabelSize(0.02);
         h_chisquare_pp_zoomin->GetXaxis()->SetTitle("Mass Shifted Amount (GeV)");
         h_chisquare_pp_zoomin->GetYaxis()->SetTitle("Width Smeared Amount (GeV)");

         for (int j = 1; j <= nbins_mass_shift; j++) {
            for (int k = 1; k <= nbins_smear; k++) {
               double xlow = h_chisquare_pp_zoomin->GetXaxis()->GetBinLowEdge(k);
               double xup  = h_chisquare_pp_zoomin->GetXaxis()->GetBinUpEdge(k);
               double ylow = h_chisquare_pp_zoomin->GetYaxis()->GetBinLowEdge(j);
               double yup  = h_chisquare_pp_zoomin->GetYaxis()->GetBinUpEdge(j);
               TBox *box = new TBox(xlow, ylow, xup, yup);
               box->SetFillStyle(0); box->SetLineColor(kBlack); box->SetLineWidth(1);
               box->Draw("same");
            }
         }

         Int_t minBinX_zoomin = -1, minBinY_zoomin = -1;
         Double_t minContent_zoomin = h_chisquare_pp_zoomin->GetMaximum();
         for (Int_t binX = 1; binX <= h_chisquare_pp_zoomin->GetNbinsX(); ++binX) {
            for (Int_t binY = 1; binY <= h_chisquare_pp_zoomin->GetNbinsY(); ++binY) {
               Double_t content = h_chisquare_pp_zoomin->GetBinContent(binX, binY);
               if (content < minContent_zoomin) {
                  minContent_zoomin = content;
                  minBinX_zoomin = binX;
                  minBinY_zoomin = binY;
               }
            }
         }

         Double_t xMin_zoomin = h_chisquare_pp_zoomin->GetXaxis()->GetBinLowEdge(minBinX_zoomin);
         Double_t xMax_zoomin = h_chisquare_pp_zoomin->GetXaxis()->GetBinUpEdge(minBinX_zoomin);
         Double_t yMin_zoomin = h_chisquare_pp_zoomin->GetYaxis()->GetBinLowEdge(minBinY_zoomin);
         Double_t yMax_zoomin = h_chisquare_pp_zoomin->GetYaxis()->GetBinUpEdge(minBinY_zoomin);
         Double_t xCenter_zoomin = h_chisquare_pp_zoomin->GetXaxis()->GetBinCenter(minBinX_zoomin);
         Double_t yCenter_zoomin = h_chisquare_pp_zoomin->GetYaxis()->GetBinCenter(minBinY_zoomin);

         if (version == 2) {
            const char *vtag = nullptr;
            if (type == 1) vtag = "";
            else if (type == 2) vtag = "tnpU_";
            else if (type == 3) vtag = "tnpD_";
            else if (type == 4) vtag = "AcoUp_";
            else if (type == 5) vtag = "AcoDown_";
            else if (type == 6) vtag = "no_bk_";
            else if (type == 7) vtag = "massrange_";
            else if (type == 8) vtag = "1D_pT_";
            if (vtag) {
               TFile *besttemplate = new TFile(besttemplate_path, "UPDATE");
               besttemplate->cd();
               if (type == 1 && minBinX_zoomin >= 1 && minBinY_zoomin >= 1
                   && h_mc_signal_pp_zoomin_not_rebinned[minBinX_zoomin - 1][minBinY_zoomin - 1]) {
                  h_mc_signal_pp_zoomin_not_rebinned[minBinX_zoomin - 1][minBinY_zoomin - 1]->Write("", 2);
               }
               TVector2 *vec = new TVector2(xCenter_zoomin, yCenter_zoomin);
               vec->Write(Form("pp_local_min_%speriod_%i", vtag, runperiod));
               besttemplate->Close();
               delete vec;
            }
         }

         TBox *box1_zoomin = new TBox(xMin_zoomin, yMin_zoomin, xMax_zoomin, yMax_zoomin);
         box1_zoomin->SetLineColor(kRed); box1_zoomin->SetLineWidth(4); box1_zoomin->SetFillStyle(0);
         box1_zoomin->Draw("same");

         dMass_pp[22]      = xCenter_zoomin;
         dWidth_pp[22]     = yCenter_zoomin;
         dMass_Err_pp[22]  = getuncertainty(h_chisquare_pp[22], 1, minBinX, minBinY);
         dWidth_Err_pp[22] = getuncertainty(h_chisquare_pp[22], 2, minBinX, minBinY);
         dMass_Err_pp[22]  += (xCenter_zoomin - xCenter);
         dWidth_Err_pp[22] += (yCenter_zoomin - yCenter);
         x_cross = dMass_Err_pp[22];
         y_cross = dWidth_Err_pp[22];

         c_2d_chisquare_ndf_pp[22]->cd();
         {
            TMarker *m;
            m = new TMarker(xCenter_zoomin - x_cross, yCenter_zoomin, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
            m = new TMarker(xCenter_zoomin + x_cross, yCenter_zoomin, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
            m = new TMarker(xCenter_zoomin, yCenter_zoomin - y_cross, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
            m = new TMarker(xCenter_zoomin, yCenter_zoomin + y_cross, 20); m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
            m = new TMarker(xCenter_zoomin, yCenter_zoomin, 20);           m->SetMarkerColor(kRed); m->SetMarkerSize(3.5); m->Draw("same");
         }
      } else {
         dMass_pp[runperiod]      = xCenter;
         dWidth_pp[runperiod]     = yCenter;
         dMass_Err_pp[runperiod]  = getuncertainty(h_chisquare_pp[runperiod], 1, minBinX, minBinY);
         dWidth_Err_pp[runperiod] = getuncertainty(h_chisquare_pp[runperiod], 2, minBinX, minBinY);
         x_cross = dMass_Err_pp[runperiod];
         y_cross = dWidth_Err_pp[runperiod];

         c_2d_chisquare_ndf_pp[runperiod]->cd();
         {
            Double_t cx = h_chisquare_pp[runperiod]->GetXaxis()->GetBinCenter(minBinX);
            Double_t cy = h_chisquare_pp[runperiod]->GetYaxis()->GetBinCenter(minBinY);
            TMarker *m;
            m = new TMarker(cx - x_cross, cy, 29); m->SetMarkerColor(kRed); m->SetMarkerSize(5.5); m->Draw("same");
            m = new TMarker(cx + x_cross, cy, 29); m->SetMarkerColor(kRed); m->SetMarkerSize(5.5); m->Draw("same");
            m = new TMarker(cx, cy - y_cross, 29); m->SetMarkerColor(kRed); m->SetMarkerSize(5.5); m->Draw("same");
            m = new TMarker(cx, cy + y_cross, 29); m->SetMarkerColor(kRed); m->SetMarkerSize(5.5); m->Draw("same");
         }
      }

      TString chi2_out = Form(chi2_saving_path, runperiod);
      chi2helpers::ensureParentDir(chi2_out);
      c_2d_chisquare_ndf_pp[runperiod]->SaveAs(chi2_out);
      if (runperiod == 22 && has_zoomin) {
         chi2helpers::ensureParentDir(chi2_saving_path_zoomin);
         c_2d_chisquare_ndf_pp_zoomin->SaveAs(chi2_saving_path_zoomin);
      }

      // Data + best-template overlay.
      c_data_mc_raw_pp[runperiod]->cd();
      c_data_mc_raw_pp[runperiod]->SetLeftMargin(0.15);
      c_data_mc_raw_pp[runperiod]->SetRightMargin(0.08);
      c_data_mc_raw_pp[runperiod]->SetBottomMargin(0.13);
      c_data_mc_raw_pp[runperiod]->SetTicks(1, 1);

      if (type != 6 && type != 1) {
         h_data_bksub_pp[runperiod]->SetTitle(Form(data_mc_title, runperiod));
         h_data_bksub_pp[runperiod]->SetMarkerColor(kRed);
         h_data_bksub_pp[runperiod]->SetMarkerSize(1.5);
         h_data_bksub_pp[runperiod]->SetMarkerStyle(kFullCircle);
         h_data_bksub_pp[runperiod]->GetYaxis()->SetTitle("Normalized counts");
         h_data_bksub_pp[runperiod]->GetXaxis()->SetTitle("m_{u^{+}u^{-}} (GeV)");
         h_data_bksub_pp[runperiod]->GetYaxis()->SetTitleFont(42);
         h_data_bksub_pp[runperiod]->GetYaxis()->SetLabelFont(42);
         h_data_bksub_pp[runperiod]->GetYaxis()->SetTitleSize(0.05);
         h_data_bksub_pp[runperiod]->GetYaxis()->SetLabelSize(0.04);
         h_data_bksub_pp[runperiod]->GetXaxis()->SetTitleFont(42);
         h_data_bksub_pp[runperiod]->GetXaxis()->SetLabelFont(42);
         h_data_bksub_pp[runperiod]->GetXaxis()->SetTitleSize(0.05);
         h_data_bksub_pp[runperiod]->GetXaxis()->SetLabelSize(0.04);
         h_data_bksub_pp[runperiod]->Draw("P");

         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerColor(kGreen);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerStyle(kFullDotLarge);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerSize(1.5);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->Draw("P SAME");
      }
      if (type == 6) {
         h_data_pp[runperiod]->SetTitle(Form(data_mc_title, runperiod));
         h_data_pp[runperiod]->SetMarkerColor(kRed);
         h_data_pp[runperiod]->SetMarkerSize(1.5);
         h_data_pp[runperiod]->SetMarkerStyle(kFullCircle);
         h_data_pp[runperiod]->GetYaxis()->SetTitle("Normalized counts");
         h_data_pp[runperiod]->GetXaxis()->SetTitle("m_{u^{+}u^{-}} (GeV)");
         h_data_pp[runperiod]->GetYaxis()->SetTitleFont(42);
         h_data_pp[runperiod]->GetYaxis()->SetLabelFont(42);
         h_data_pp[runperiod]->GetYaxis()->SetTitleSize(0.05);
         h_data_pp[runperiod]->GetYaxis()->SetLabelSize(0.04);
         h_data_pp[runperiod]->GetXaxis()->SetTitleFont(42);
         h_data_pp[runperiod]->GetXaxis()->SetLabelFont(42);
         h_data_pp[runperiod]->GetXaxis()->SetTitleSize(0.05);
         h_data_pp[runperiod]->GetXaxis()->SetLabelSize(0.04);

         h_data_pp[runperiod]->Draw("P");
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerColor(kGreen);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerStyle(kFullDotLarge);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerSize(1.5);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->Draw("P SAME");
      }
      if (type == 1) {
         // Nominal: overlay the vacuum template (pre-pT-reweight PbPb MC,
         // FA_nominal_4 ≡ inclusive centrality) plus a ratio pad.
         TFile *f_temp_signal = chi2helpers::openOrWarn(PP_PBPB_OUTPUT_DIR + "mc_signal.root",
                                                       "plottingandformattingpp f_temp_signal");
         TH1D *vaccum_plot = chi2helpers::getOrWarn<TH1D>(f_temp_signal, Form("FA_nominal_%i", 4),
                                                          "plottingandformattingpp vaccum_plot");
         if (vaccum_plot) {
            this->areanormalize(vaccum_plot);
            vaccum_plot->Rebin(4);
         }

         TH1D *h_ratio        = (TH1D *)h_data_pp[runperiod]->Clone("h_ratio");
         TH1D *h_ratio_vaccum = (TH1D *)h_data_pp[runperiod]->Clone("h_ratio_vaccum");

         double tmargin = gPad->GetTopMargin();
         double bmargin = gPad->GetBottomMargin();
         double lmargin = gPad->GetLeftMargin();
         double rmargin = gPad->GetRightMargin();
         (void)bmargin;

         TPad *pad1 = new TPad("pad1", "Top pad", 0, 0.25, 1, 1.0);
         pad1->SetTopMargin(tmargin);
         pad1->SetBottomMargin(0.02);
         pad1->SetLeftMargin(lmargin);
         pad1->SetRightMargin(rmargin);
         pad1->SetLogy();
         pad1->Draw();
         pad1->cd();

         h_data_pp[runperiod]->SetTitleFont(62);
         h_data_pp[runperiod]->SetMarkerColor(kBlack);
         h_data_pp[runperiod]->SetMarkerSize(1);
         h_data_pp[runperiod]->SetMarkerStyle(kFullCircle);
         h_data_pp[runperiod]->GetYaxis()->SetTitle("Normalized Counts");
         h_data_pp[runperiod]->GetXaxis()->SetTitle("");
         h_data_pp[runperiod]->GetYaxis()->SetTitleFont(42);
         h_data_pp[runperiod]->GetYaxis()->SetLabelFont(42);
         h_data_pp[runperiod]->GetYaxis()->SetTitleSize(0.05);
         h_data_pp[runperiod]->GetYaxis()->SetLabelSize(0.04);
         h_data_pp[runperiod]->GetXaxis()->SetTitleFont(42);
         h_data_pp[runperiod]->GetXaxis()->SetLabelFont(42);
         h_data_pp[runperiod]->GetXaxis()->SetTitleSize(0.05);
         h_data_pp[runperiod]->GetXaxis()->SetLabelSize(0.04);
         h_data_pp[runperiod]->SetLineWidth(1);
         h_data_pp[runperiod]->GetXaxis()->SetLabelSize(0);
         h_data_pp[runperiod]->Draw("P");

         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerColor(kBlue + 1);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerStyle(kFullCircle);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetMarkerSize(0);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetFillColor(kBlue + 1);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetFillStyle(3004);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetLineWidth(1);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->SetLineColor(kBlue + 1);
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->Draw("HIST SAME");

         if (vaccum_plot) {
            std::cout << "For vaccum, the chi2 value is "
                      << myownfunctionchi2(h_data_pp[runperiod], vaccum_plot) << std::endl;
         }
         std::cout << "For best template, the chi2 value is "
                   << myownfunctionchi2(h_data_pp[runperiod], h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]) << std::endl;

         TSpline3 *spline = nullptr;
         if (vaccum_plot) {
            const int nBins = vaccum_plot->GetNbinsX();
            std::vector<double> x, y;
            for (int i = 1; i <= nBins; i++) {
               x.push_back(vaccum_plot->GetBinCenter(i));
               y.push_back(vaccum_plot->GetBinContent(i));
            }
            spline = new TSpline3("spline", x.data(), y.data(), nBins, "b1e1", 0, 0);
            spline->SetLineWidth(2);
            spline->SetLineColor(kRed + 1);
         }

         TPaveText *pt = new TPaveText(0.25, 0.6, 0.35, 0.8, "NDC");
         pt->SetFillColor(0);
         pt->SetTextFont(62);
         pt->SetTextSize(0.03);
         pt->SetBorderSize(0);
         pt->AddText("Nominal");
         pt->AddText("|#eta| < 2.4");
         pt->AddText("Left: vaccum, Right: best template");
         if (vaccum_plot) {
            pt->AddText(Form("Region 1 is %.3f, %.3f",
                             this->myownfunctionchi2partial(h_data_pp[runperiod], vaccum_plot, 1),
                             this->myownfunctionchi2partial(h_data_pp[runperiod], h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod], 1)));
            pt->AddText(Form("Region 2 is %.3f, %.3f",
                             this->myownfunctionchi2partial(h_data_pp[runperiod], vaccum_plot, 2),
                             this->myownfunctionchi2partial(h_data_pp[runperiod], h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod], 2)));
            pt->AddText(Form("Region 3 is %.3f, %.3f",
                             this->myownfunctionchi2partial(h_data_pp[runperiod], vaccum_plot, 3),
                             this->myownfunctionchi2partial(h_data_pp[runperiod], h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod], 3)));
            pt->AddText(Form("Total is %.3f, %.3f",
                             this->myownfunctionchi2(h_data_pp[runperiod], vaccum_plot),
                             this->myownfunctionchi2(h_data_pp[runperiod], h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod])));
         }
         pt->Draw();

         TLegend *leg = new TLegend(0.6, 0.7, 0.9, 0.85);
         leg->SetBorderSize(0);
         leg->SetFillStyle(0);
         leg->SetTextSize(0.03);
         leg->SetTextFont(62);
         leg->AddEntry(h_data_pp[runperiod], "Data", "P");
         leg->AddEntry(h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod], "Best fit template", "F");
         if (spline) leg->AddEntry(spline, "Vacuum template", "l");
         leg->Draw();

         if (spline) {
            spline->SetNpx(1000);
            spline->Draw("C SAME");
         }
         h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]->Draw("HIST SAME");
         h_data_pp[runperiod]->Draw("P SAME");

         CMS_lumi(pad1, 13, 10);

         c_data_mc_raw_pp[runperiod]->cd();
         c_data_mc_raw_pp[runperiod]->SetBottomMargin(0.01);
         TPad *pad2 = new TPad("pad2", "Ratio pad", 0, 0.02, 1, 0.25);
         pad2->SetTopMargin(0.03);
         pad2->SetBottomMargin(0.35);
         pad2->SetLeftMargin(lmargin);
         pad2->SetRightMargin(rmargin);
         pad2->Draw();
         pad2->cd();

         h_ratio->Divide(h_mc_signal_pp[minBinX - 1][minBinY - 1][runperiod]);
         if (vaccum_plot) h_ratio_vaccum->Divide(vaccum_plot);

         h_ratio->SetTitle("");
         h_ratio->GetYaxis()->SetTitle("Data / Template");
         h_ratio->GetXaxis()->SetTitle("m_{#mu^{+}#mu^{-}} (GeV)");
         h_ratio->GetYaxis()->SetTitleFont(42);
         h_ratio->GetYaxis()->SetLabelFont(42);
         h_ratio->GetYaxis()->SetTitleSize(0.1);
         h_ratio->GetYaxis()->SetLabelSize(0.1);
         h_ratio->GetXaxis()->SetTitleFont(42);
         h_ratio->GetXaxis()->SetLabelFont(42);
         h_ratio->GetXaxis()->SetTitleSize(0.15);
         h_ratio->GetXaxis()->SetLabelSize(0.15);
         h_ratio->SetLineWidth(1);
         h_ratio->GetYaxis()->SetTitleOffset(0.4);
         h_ratio_vaccum->SetLineColor(kRed);
         h_ratio_vaccum->SetMarkerColor(kRed);
         h_ratio_vaccum->SetMarkerStyle(kFullCircle);
         h_ratio_vaccum->SetMarkerSize(1);
         h_ratio->SetLineColor(kBlue);
         h_ratio->SetMarkerStyle(kFullCircle);
         h_ratio->SetMarkerSize(1);
         h_ratio->SetMarkerColor(kBlue);
         h_ratio->SetMinimum(0.5);
         h_ratio->SetMaximum(1.5);
         h_ratio->Draw("P");
         if (vaccum_plot) h_ratio_vaccum->Draw("P SAME");

         TLine *line = new TLine(h_ratio->GetXaxis()->GetXmin(), 1.0,
                                 h_ratio->GetXaxis()->GetXmax(), 1.0);
         line->SetLineStyle(2);
         line->Draw("SAME");
      }

      if (type != 1) {
         TPaveText *pt1 = new TPaveText(0.15, 0.7, 0.5, 0.8, "NDC");
         pt1->AddText("Red is data");
         pt1->AddText("Green is best template");
         pt1->SetTextSize(0.03);
         pt1->SetTextAlign(22);
         pt1->SetFillStyle(0);
         pt1->SetBorderSize(0);
         pt1->SetLineColor(0);
         pt1->SetTextColor(1);
         pt1->Draw();
      }

      TString data_mc_out = Form(data_mc_saving_path, runperiod);
      chi2helpers::ensureParentDir(data_mc_out);
      c_data_mc_raw_pp[runperiod]->SaveAs(data_mc_out);

      // Data vs data-bksub overlay.
      c_data_data_bk_pp[runperiod]->cd();
      c_data_data_bk_pp[runperiod]->SetLogy();
      h_data_pp[runperiod]->SetTitle(Form(data_data_title, runperiod));
      h_data_pp[runperiod]->SetMarkerColor(kRed);
      h_data_pp[runperiod]->SetMarkerStyle(kFullCircle);
      h_data_pp[runperiod]->Draw("P");
      h_data_pp[runperiod]->Draw("TEXT SAME");
      h_data_bksub_pp[runperiod]->SetMarkerStyle(kFullDotLarge);
      h_data_bksub_pp[runperiod]->SetMarkerColor(kGreen);
      h_data_bksub_pp[runperiod]->Draw("P SAME");

      TPaveText *pt = new TPaveText(0.1, 0.8, 0.5, 0.9, "NDC");
      pt->AddText("Red is data, green is data - bk, blue is bk");
      pt->SetTextSize(0.04);
      pt->SetTextAlign(22);
      pt->Draw();

      TString data_data_out = Form(data_data_saving_path, runperiod);
      chi2helpers::ensureParentDir(data_data_out);
      c_data_data_bk_pp[runperiod]->SaveAs(data_data_out);
   }

   // Per-runperiod summary TGraphs into the shared version-keyed file.
   g_pp_dmass  = new TGraphErrors(23, xposition, dMass_pp,  xposition_err, dMass_Err_pp);
   g_pp_dwidth = new TGraphErrors(23, xposition, dWidth_pp, xposition_err, dWidth_Err_pp);

   TString savingrootfilename = PP_CHI2_DIR + Form("All_plots_version_%d.root", version);
   chi2helpers::ensureParentDir(savingrootfilename);
   TFile *temp = new TFile(savingrootfilename, "UPDATE");
   temp->cd();

   const char *gM = nullptr;
   const char *gW = nullptr;
   if (type == 1) { gM = "pp_dM_chi2_raw_nominal";           gW = "pp_dWidth_chi2_raw_nominal"; }
   if (type == 2) { gM = "pp_dM_chi2_raw_tnpU";              gW = "pp_dWidth_chi2_raw_tnpU"; }
   if (type == 3) { gM = "pp_dM_chi2_raw_tnpD";              gW = "pp_dWidth_chi2_raw_tnpD"; }
   if (type == 4) { gM = "pp_dM_chi2_raw_acoup";             gW = "pp_dWidth_chi2_raw_acoup"; }
   if (type == 5) { gM = "pp_dM_chi2_raw_acodown";           gW = "pp_dWidth_chi2_raw_acodown"; }
   if (type == 6) { gM = "pp_dM_chi2_raw_nominal_no_bk";     gW = "pp_dWidth_chi2_raw_nominal_no_bk"; }
   if (type == 7) { gM = "pp_dM_chi2_raw_nominal_mass_range"; gW = "pp_dWidth_chi2_raw_nominal_mass_range"; }
   if (type == 8) { gM = "pp_dM_chi2_raw_nominal_1D_pT";     gW = "pp_dWidth_chi2_raw_nominal_1D_pT"; }
   if (gM) { g_pp_dmass->Write(gM, 2); g_pp_dwidth->Write(gW, 2); }

   temp->Close();
}

// =============================================================================
// Sanity check on per-bin data positivity
// =============================================================================
void chisquaretest::bincontentcheck(bool isbk)
{
   int nbins;
   for (int cent = 0; cent < nbins_cent; cent++) {
      if (!h_data[cent] || !h_data_bksub[cent]) continue;
      nbins = isbk ? h_data[cent]->GetNbinsX() : h_data_bksub[cent]->GetNbinsX();
      for (int bin = 1; bin <= nbins; bin++) {
         if (!isbk && h_data[cent]->GetBinContent(bin) <= 0)
            std::cout << "Warning: Cent " << this->cenlowlimit[cent] << " " << this->cenhighlimit[cent] << " Bin: " << bin << " is <= 0 !" << std::endl;
         if ( isbk && h_data_bksub[cent]->GetBinContent(bin) <= 0)
            std::cout << "Warning(bksub): Cent " << this->cenlowlimit[cent] << " " << this->cenhighlimit[cent] << " Bin: " << bin << " is <= 0 !" << std::endl;
      }
   }
}

// =============================================================================
// Histogram rebinning
// =============================================================================
void chisquaretest::RebinAll(int type)
{
   for (int cent = 0; cent < nbins_cent; cent++) {
      if (!h_data[cent] || !h_data_bksub[cent]) continue;
      h_data[cent]      ->Rebin(4);
      h_data_bksub[cent]->Rebin(4);
      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            if (h_mc_signal[shift][smear][cent])        h_mc_signal[shift][smear][cent]       ->Rebin(4);
            if (h_mc_signal_zoomin[shift][smear][cent]) h_mc_signal_zoomin[shift][smear][cent]->Rebin(4);
         }
      }
   }
}

void chisquaretest::RebinAllpp(int type)
{
   for (int runperiod = 0; runperiod < 23; runperiod++) {
      if (!h_data_pp[runperiod] || !h_data_bksub_pp[runperiod]) continue;
      h_data_pp[runperiod]      ->Rebin(4);
      h_data_bksub_pp[runperiod]->Rebin(4);

      // Templates are shared across runperiods (only differ at runperiod=22),
      // so they only need to be rebinned once.
      for (int shift = 0; shift < nbins_mass_shift; shift++) {
         for (int smear = 0; smear < nbins_smear; smear++) {
            if (runperiod == 0 && h_mc_signal_pp[shift][smear][runperiod]) {
               h_mc_signal_pp[shift][smear][runperiod]->Rebin(4);
               if (h_mc_signal_pp_zoomin[shift][smear]) {
                  h_mc_signal_pp_zoomin[shift][smear]->Rebin(4);
               }
            }
         }
      }
   }
}

// =============================================================================
// 1D linear-interpolation Δχ²=2.3 crossing for uncertainty
// =============================================================================
Double_t chisquaretest::getuncertainty(TH2D *h_1, int type, Int_t minBinX, Int_t minBinY)
{
   const double threshold = 2.3;
   const double chi2_min    = h_1->GetBinContent(minBinX, minBinY);
   const double chi2_target = chi2_min + threshold;

   if (type == 1) {
      int bin_before_L = -1, bin_after_L = -1, bin_before_R = -1, bin_after_R = -1;
      double chi2_before_L = 0, chi2_after_L = 0, chi2_before_R = 0, chi2_after_R = 0;

      for (int binx = minBinX + 1; binx <= h_1->GetNbinsX(); ++binx) {
         double chi2_bin = h_1->GetBinContent(binx, minBinY);
         if (chi2_bin > chi2_target) {
            bin_before_R = binx - 1; bin_after_R = binx;
            chi2_before_R = h_1->GetBinContent(bin_before_R, minBinY); chi2_after_R = chi2_bin;
            break;
         }
      }
      for (int binx = minBinX - 1; binx >= 1; --binx) {
         double chi2_bin = h_1->GetBinContent(binx, minBinY);
         if (chi2_bin > chi2_target) {
            bin_before_L = binx; bin_after_L = binx + 1;
            chi2_before_L = chi2_bin; chi2_after_L = h_1->GetBinContent(bin_after_L, minBinY);
            break;
         }
      }

      double x_cross_L = -999, x_cross_R = -999;
      bool found_L = (bin_before_L != -1 && bin_after_L != -1);
      bool found_R = (bin_before_R != -1 && bin_after_R != -1);

      if (found_L) {
         double x_before_L = h_1->GetXaxis()->GetBinCenter(bin_before_L);
         double x_after_L  = h_1->GetXaxis()->GetBinCenter(bin_after_L);
         x_cross_L = (chi2_before_L * x_before_L + chi2_after_L * x_after_L) / (chi2_before_L + chi2_after_L);
      }
      if (found_R) {
         double x_before_R = h_1->GetXaxis()->GetBinCenter(bin_before_R);
         double x_after_R  = h_1->GetXaxis()->GetBinCenter(bin_after_R);
         x_cross_R = (chi2_before_R * x_before_R + chi2_after_R * x_after_R) / (chi2_before_R + chi2_after_R);
      }

      const double minBinCenterX = h_1->GetXaxis()->GetBinCenter(minBinX);
      if (found_L && found_R) {
         double dist_L = fabs(x_cross_L - minBinCenterX);
         double dist_R = fabs(x_cross_R - minBinCenterX);
         if (dist_L > dist_R) { std::cout << "Using LEFT threshold crossing at x = "  << x_cross_L << std::endl; return dist_L; }
         else                 { std::cout << "Using RIGHT threshold crossing at x = " << x_cross_R << std::endl; return dist_R; }
      } else if (found_L) { std::cout << "Using LEFT threshold crossing at x = "  << x_cross_L << std::endl; return fabs(x_cross_L - minBinCenterX); }
      else if (found_R)   { std::cout << "Using RIGHT threshold crossing at x = " << x_cross_R << std::endl; return fabs(x_cross_R - minBinCenterX); }
      else                { std::cout << "No threshold crossing found!" << std::endl; return -99; }
   } else if (type == 2) {
      int bin_before_B = -1, bin_after_B = -1, bin_before_T = -1, bin_after_T = -1;
      double chi2_before_B = 0, chi2_after_B = 0, chi2_before_T = 0, chi2_after_T = 0;

      for (int biny = minBinY - 1; biny >= 1; --biny) {
         double chi2_bin = h_1->GetBinContent(minBinX, biny);
         if (chi2_bin > chi2_target) {
            bin_before_B = biny + 1; bin_after_B = biny;
            chi2_before_B = h_1->GetBinContent(bin_before_B, minBinX); chi2_after_B = chi2_bin;
            break;
         }
      }
      for (int biny = minBinY + 1; biny <= h_1->GetNbinsY(); ++biny) {
         double chi2_bin = h_1->GetBinContent(minBinX, biny);
         if (chi2_bin > chi2_target) {
            bin_before_T = biny - 1; bin_after_T = biny;
            chi2_before_T = h_1->GetBinContent(bin_before_T, minBinX); chi2_after_T = chi2_bin;
            break;
         }
      }

      double y_cross_B = -999, y_cross_T = -999;
      bool found_B = (bin_before_B != -1 && bin_after_B != -1);
      bool found_T = (bin_before_T != -1 && bin_after_T != -1);

      if (found_B) {
         double y_before_B = h_1->GetYaxis()->GetBinCenter(bin_before_B);
         double y_after_B  = h_1->GetYaxis()->GetBinCenter(bin_after_B);
         y_cross_B = (chi2_before_B * y_before_B + chi2_after_B * y_after_B) / (chi2_before_B + chi2_after_B);
      }
      if (found_T) {
         double y_before_T = h_1->GetYaxis()->GetBinCenter(bin_before_T);
         double y_after_T  = h_1->GetYaxis()->GetBinCenter(bin_after_T);
         y_cross_T = (chi2_before_T * y_before_T + chi2_after_T * y_after_T) / (chi2_before_T + chi2_after_T);
      }

      const double minBinCenterY = h_1->GetYaxis()->GetBinCenter(minBinY);
      if (found_B && found_T) {
         double dist_B = fabs(y_cross_B - minBinCenterY);
         double dist_T = fabs(y_cross_T - minBinCenterY);
         if (dist_B > dist_T) { std::cout << "Using BOTTOM threshold crossing at y = " << y_cross_B << std::endl; return dist_B; }
         else                 { std::cout << "Using TOP threshold crossing at y = "    << y_cross_T << std::endl; return dist_T; }
      } else if (found_B) { std::cout << "Using BOTTOM threshold crossing at y = " << y_cross_B << std::endl; return fabs(y_cross_B - minBinCenterY); }
      else if (found_T)   { std::cout << "Using TOP threshold crossing at y = "    << y_cross_T << std::endl; return fabs(y_cross_T - minBinCenterY); }
      else                { std::cout << "No threshold crossing found!" << std::endl; return -99; }
   } else {
      std::cout << "You should never see this" << std::endl;
      return -99;
   }
}

// =============================================================================
// Per-bin χ² (bin-by-bin (data − model)² / σ²)
// =============================================================================
Double_t chisquaretest::myownfunctionchi2(TH1D *h1, TH1D *h2)
{
   int nbinsh1 = h1->GetNbinsX();
   int nbinsh2 = h2->GetNbinsX();
   if (nbinsh1 != nbinsh2) {
      std::cerr << "Warning: h1 and h2 have different bin numbers! " << nbinsh1 << " " << nbinsh2 << std::endl;
      return -99;
   }

   Double_t chi2 = 0;
   for (int i = 1; i <= nbinsh1; i++) {
      double num = TMath::Power((h1->GetBinContent(i) - h2->GetBinContent(i)), 2);
      double den = TMath::Power((h1->GetBinError(i)), 2) + TMath::Power((h2->GetBinError(i)), 2);
      if (h1->GetBinContent(i) <= 0) {
         std::cerr << "Warning: Bin " << i << " has zero errors/missing bins/ missing bins after bksub for data. Not Skipped" << std::endl;
      }
      chi2 += num / den;
   }
   return chi2;
}

Double_t chisquaretest::myownfunctionchi2partial(TH1D *h1, TH1D *h2, int position)
{
   int nbinsh1 = h1->GetNbinsX();
   int nbinsh2 = h2->GetNbinsX();
   if (nbinsh1 != nbinsh2) {
      std::cerr << "Warning: h1 and h2 have different bin numbers! " << nbinsh1 << " " << nbinsh2 << std::endl;
      return -99;
   }

   int binstart = 0, binend = 0;
   if      (position == 1) { binstart =  1; binend = 10; }
   else if (position == 2) { binstart = 11; binend = 20; }
   else if (position == 3) { binstart = 21; binend = 30; }

   Double_t chi2 = 0;
   for (int i = binstart; i <= binend; i++) {
      double num = TMath::Power((h1->GetBinContent(i) - h2->GetBinContent(i)), 2);
      double den = TMath::Power((h1->GetBinError(i)), 2) + TMath::Power((h2->GetBinError(i)), 2);
      if (h1->GetBinContent(i) <= 0) {
         std::cerr << "Warning: Bin " << i << " has zero errors/missing bins/ missing bins after bksub for data. Not Skipped" << std::endl;
      }
      chi2 += num / den;
   }
   return chi2;
}

// =============================================================================
// 2D contour extraction via linear interpolation of (Δχ²=2.3, Δχ²=5.99) crossings
// =============================================================================
void chisquaretest::getcontour(TH2D *h1, int type, Int_t minBinX, Int_t minBinY, Double_t minBinContent, Double_t *arrayleft, Double_t *arrayright)
{
   localmin_x = h1->GetXaxis()->GetBinCenter(minBinX);
   localmin_y = h1->GetYaxis()->GetBinCenter(minBinY);

   for (int i = 0; i < nbins_smear; i++) {
      contour_x_left_before_onesig_HI[i]  = -99;
      contour_x_left_after_onesig_HI[i]   = -99;
      contour_x_right_before_onesig_HI[i] = -99;
      contour_x_right_after_onesig_HI[i]  = -99;
      contour_x_left_before_twosig_HI[i]  = -99;
      contour_x_left_after_twosig_HI[i]   = -99;
      contour_x_right_before_twosig_HI[i] = -99;
      contour_x_right_after_twosig_HI[i]  = -99;
      contour_x_left_weighted_twosig[i]   = -99;
      contour_x_right_weighted_twosig[i]  = -99;
      contour_x_left_weighted_onesig[i]   = -99;
      contour_x_right_weighted_onesig[i]  = -99;
   }

   double nbinsx = h1->GetNbinsX();
   double nbinsy = h1->GetNbinsY();
   double threshold   = minBinContent + 2.30;
   double threshold_2 = minBinContent + 5.99;

   // 1σ contour
   for (int yindex = 1; yindex <= nbinsy; yindex++) {
      bool isleft = true;
      for (int xindex = 1; xindex <= nbinsx; xindex++) {
         double bincontent = h1->GetBinContent(xindex, yindex);
         if (bincontent < threshold && isleft) {
            double binleft_1        = h1->GetBinContent(xindex - 1, yindex);
            double binleft_2        = bincontent;
            double binleft_1_center = h1->GetXaxis()->GetBinCenter(xindex - 1);
            double binleft_2_center = h1->GetXaxis()->GetBinCenter(xindex);
            contour_x_left_before_onesig_HI[yindex - 1] = xindex - 1;
            contour_x_left_after_onesig_HI[yindex - 1]  = xindex;
            contour_x_left_weighted_onesig[yindex - 1]  = (binleft_1_center * binleft_1 + binleft_2_center * binleft_2) / (binleft_1 + binleft_2);
            isleft = false;
         }
         if (bincontent > threshold && !isleft) {
            double binright_1        = h1->GetBinContent(xindex - 1, yindex);
            double binright_2        = bincontent;
            double binright_1_center = h1->GetXaxis()->GetBinCenter(xindex - 1);
            double binright_2_center = h1->GetXaxis()->GetBinCenter(xindex);
            contour_x_right_before_onesig_HI[yindex - 1] = xindex - 1;
            contour_x_right_after_onesig_HI[yindex - 1]  = xindex;
            contour_x_right_weighted_onesig[yindex - 1]  = (binright_1_center * binright_1 + binright_2_center * binright_2) / (binright_1 + binright_2);
            break;
         }
      }
   }

   // 2σ contour
   for (int yindex = 1; yindex <= nbinsy; yindex++) {
      bool isleft = true;
      for (int xindex = 1; xindex <= nbinsx; xindex++) {
         double bincontent = h1->GetBinContent(xindex, yindex);
         if (bincontent < threshold_2 && isleft) {
            double binleft_1        = h1->GetBinContent(xindex - 1, yindex);
            double binleft_2        = bincontent;
            double binleft_1_center = h1->GetXaxis()->GetBinCenter(xindex - 1);
            double binleft_2_center = h1->GetXaxis()->GetBinCenter(xindex);
            contour_x_left_before_twosig_HI[yindex - 1] = xindex - 1;
            contour_x_left_after_twosig_HI[yindex - 1]  = xindex;
            contour_x_left_weighted_twosig[yindex - 1]  = (binleft_1_center * binleft_1 + binleft_2_center * binleft_2) / (binleft_1 + binleft_2);
            isleft = false;
         }
         if (bincontent > threshold_2 && !isleft) {
            double binright_1        = h1->GetBinContent(xindex - 1, yindex);
            double binright_2        = bincontent;
            double binright_1_center = h1->GetXaxis()->GetBinCenter(xindex - 1);
            double binright_2_center = h1->GetXaxis()->GetBinCenter(xindex);
            contour_x_right_before_twosig_HI[yindex - 1] = xindex - 1;
            contour_x_right_after_twosig_HI[yindex - 1]  = xindex;
            contour_x_right_weighted_twosig[yindex - 1]  = (binright_1_center * binright_1 + binright_2_center * binright_2) / (binright_1 + binright_2);
            break;
         }
      }
   }
}

// =============================================================================
// Contour drawing + optional save into a passed-in TFile (used by plotting,
// kept here for completeness in Phase 1)
// =============================================================================
void chisquaretest::drawcontour(TGraph *onesig_left, TGraph *onesig_right, TGraph *twosig_left, TGraph *twosig_right, int iteration, bool ispp, TString contourtitle, TString contoursaving, int typeofpp, TFile *f1)
{
   onesig_left  = RemoveInvalidPoints(onesig_left);
   onesig_right = RemoveInvalidPoints(onesig_right);
   twosig_left  = RemoveInvalidPoints(twosig_left);
   twosig_right = RemoveInvalidPoints(twosig_right);

   onesig_left = CombineGraphsToCircle(onesig_left, onesig_right);
   twosig_left = CombineGraphsToCircle(twosig_left, twosig_right);

   onesig_left->GetXaxis()->SetLabelSize(0.03);
   onesig_left->GetYaxis()->SetLabelSize(0.03);
   TCanvas *temp_c1 = new TCanvas("temp_c1", "", 1000, 1000);
   temp_c1->cd();
   temp_c1->SetTitle("");
   temp_c1->SetTopMargin(0.07);
   temp_c1->SetRightMargin(0.05);
   temp_c1->SetLeftMargin(0.14);
   temp_c1->SetBottomMargin(0.12);
   temp_c1->SetFrameLineWidth(5);
   temp_c1->SetTickx(1);
   temp_c1->SetTicky(1);

   if (!ispp) {
      onesig_left->GetXaxis()->SetLimits(   raw_mass_shift_array_low[iteration], raw_mass_shift_array_high[iteration]);
      onesig_left->GetYaxis()->SetLimits(   raw_mass_smear_array_low[iteration], raw_mass_smear_array_high[iteration]);
      onesig_left->GetXaxis()->SetRangeUser(raw_mass_shift_array_low[iteration], raw_mass_shift_array_high[iteration]);
      onesig_left->GetYaxis()->SetRangeUser(raw_mass_smear_array_low[iteration], raw_mass_smear_array_high[iteration]);
   } else {
      if (typeofpp == 6) {
         onesig_left->GetXaxis()->SetLimits(   raw_pp_mass_shift_low_without_bk, raw_pp_mass_shift_high_without_bk);
         onesig_left->GetYaxis()->SetLimits(   raw_pp_smear_low_without_bk,      raw_pp_smear_high_without_bk);
         onesig_left->GetXaxis()->SetRangeUser(raw_pp_mass_shift_low_without_bk, raw_pp_mass_shift_high_without_bk);
         onesig_left->GetYaxis()->SetRangeUser(raw_pp_smear_low_without_bk,      raw_pp_smear_high_without_bk);
      } else if (typeofpp == 7) {
         onesig_left->GetXaxis()->SetLimits(   raw_pp_mass_shift_low_mass_range, raw_pp_mass_shift_high_mass_range);
         onesig_left->GetYaxis()->SetLimits(   raw_pp_smear_low_mass_range,      raw_pp_smear_high_mass_range);
         onesig_left->GetXaxis()->SetRangeUser(raw_pp_mass_shift_low_mass_range, raw_pp_mass_shift_high_mass_range);
         onesig_left->GetYaxis()->SetRangeUser(raw_pp_smear_low_mass_range,      raw_pp_smear_high_mass_range);
      } else {
         onesig_left->GetXaxis()->SetLimits(   raw_pp_mass_shift_low_with_bk, raw_pp_mass_shift_high_with_bk);
         onesig_left->GetYaxis()->SetLimits(   raw_pp_smear_low_with_bk,      raw_pp_smear_high_with_bk);
         onesig_left->GetXaxis()->SetRangeUser(raw_pp_mass_shift_low_with_bk, raw_pp_mass_shift_high_with_bk);
         onesig_left->GetYaxis()->SetRangeUser(raw_pp_smear_low_with_bk,      raw_pp_smear_high_with_bk);
      }
   }

   onesig_left->GetXaxis()->SetTitle("#Deltam_{TFM} (GeV)");
   onesig_left->GetYaxis()->SetTitle("#Delta#Gamma_{TFM} (GeV)");
   onesig_left->SetTitle("");

   onesig_left->SetMarkerSize(2);
   onesig_left->SetMarkerColor(kBlue - 3);
   onesig_left->SetLineWidth(3);
   onesig_left->SetLineColor(kBlue - 3);
   onesig_left->SetLineStyle(2);
   onesig_left->SetMarkerStyle(21);
   onesig_left->GetXaxis()->SetTitleSize(0.05);
   onesig_left->GetYaxis()->SetTitleSize(0.05);
   onesig_left->GetYaxis()->SetTitleOffset(1.4);
   onesig_left->GetXaxis()->SetLabelSize(0.04);
   onesig_left->GetYaxis()->SetLabelSize(0.04);

   onesig_right->SetMarkerSize(2); onesig_right->SetMarkerColor(kGreen); onesig_right->SetLineWidth(3); onesig_right->SetLineColor(kGreen); onesig_right->SetMarkerStyle(21);
   twosig_left ->SetMarkerSize(2); twosig_left ->SetMarkerColor(kRose);  twosig_left ->SetLineWidth(3); twosig_left ->SetLineColor(kRose);  twosig_left ->SetLineStyle(2); twosig_left->SetMarkerStyle(21);
   twosig_right->SetMarkerSize(2); twosig_right->SetMarkerColor(kMagenta); twosig_right->SetLineWidth(3); twosig_right->SetLineColor(kMagenta); twosig_right->SetMarkerStyle(21);

   onesig_left->Draw("AP L");
   twosig_left->Draw("PL SAME");

   TLegend *legend = new TLegend(0.75, 0.75, 0.9, 0.85);
   legend->AddEntry(onesig_left, "68.27% CL", "PL");
   legend->AddEntry(twosig_left, "95.45% CL", "PL");
   legend->SetTextSize(0.03);
   legend->SetTextFont(42);
   legend->SetBorderSize(0);
   legend->SetLineColor(kBlack);
   legend->SetLineWidth(0);
   legend->SetFillColorAlpha(kWhite, 0.1);
   legend->Draw();
   CMS_lumi(temp_c1, 13, 10);
   temp_c1->SaveAs(contoursaving);

   if (f1 != nullptr) {
      f1->cd();
      temp_c1->Write(contourtitle, 2);
      f1->Close();
   }
}

TGraph *chisquaretest::RemoveInvalidPoints(TGraph *originalGraph)
{
   std::vector<double> validX, validY;
   int nPoints = originalGraph->GetN();
   for (int i = 0; i < nPoints; ++i) {
      double x, y;
      originalGraph->GetPoint(i, x, y);
      if (x != -99) { validX.push_back(x); validY.push_back(y); }
   }
   return new TGraph(validX.size(), validX.data(), validY.data());
}

TGraph *chisquaretest::CombineGraphsToCircle(TGraph *graph1, TGraph *graph2)
{
   std::vector<double> xCombined, yCombined;
   int n1 = graph1->GetN();
   for (int i = 0; i < n1; ++i) {
      double x, y;
      graph1->GetPoint(i, x, y);
      xCombined.push_back(x);
      yCombined.push_back(y);
   }

   int n2 = graph2->GetN();
   std::vector<double> xRight, yRight;
   for (int i = 0; i < n2; ++i) {
      double x, y;
      graph2->GetPoint(i, x, y);
      xRight.push_back(x);
      yRight.push_back(y);
   }
   std::reverse(xRight.begin(), xRight.end());
   std::reverse(yRight.begin(), yRight.end());
   xCombined.insert(xCombined.end(), xRight.begin(), xRight.end());
   yCombined.insert(yCombined.end(), yRight.begin(), yRight.end());

   double xStart, yStart;
   graph1->GetPoint(0, xStart, yStart);
   xCombined.push_back(xStart);
   yCombined.push_back(yStart);

   return new TGraph(xCombined.size(), xCombined.data(), yCombined.data());
}

// =============================================================================
// Save the χ² minimum and its (region_size × region_size) neighborhood to a
// text file. Reads later via readlimit / readlimitpp to seed the zoom-in scan.
// =============================================================================
void chisquaretest::saveChi2Region(TH2D *hist, int binX_min, int binY_min, int my_case, int iteration, int region_size, bool ispp, int version)
{
   if (region_size % 2 == 0) {
      std::cerr << "Warning: Region size (" << region_size
                << ") is even. It is recommended to use an odd size for symmetrical regions.\n";
   }

   int half_size = region_size / 2;
   int binX_low  = std::max(1,                  binX_min - half_size);
   int binX_high = std::min(hist->GetNbinsX(),  binX_min + half_size - (region_size % 2 == 0 ? 1 : 0));
   int binY_low  = std::max(1,                  binY_min - half_size);
   int binY_high = std::min(hist->GetNbinsY(),  binY_min + half_size - (region_size % 2 == 0 ? 1 : 0));

   double x_low  = hist->GetXaxis()->GetBinLowEdge(binX_low);
   double x_high = hist->GetXaxis()->GetBinUpEdge(binX_high);
   double y_low  = hist->GetYaxis()->GetBinLowEdge(binY_low);
   double y_high = hist->GetYaxis()->GetBinUpEdge(binY_high);

   double x_min = hist->GetXaxis()->GetBinCenter(binX_min);
   double y_min = hist->GetYaxis()->GetBinCenter(binY_min);

   // Visual markers at the region corners; only meaningful if the calling
   // plotting code drew the parent canvas. Harmless if no canvas is current.
   TMarker *marker_L = new TMarker(x_low,  y_min,  20); marker_L->SetMarkerColor(kGreen); marker_L->SetMarkerSize(3.5); marker_L->Draw("same");
   TMarker *marker_R = new TMarker(x_high, y_min,  20); marker_R->SetMarkerColor(kGreen); marker_R->SetMarkerSize(3.5); marker_R->Draw("same");
   TMarker *marker_T = new TMarker(x_min,  y_high, 20); marker_T->SetMarkerColor(kGreen); marker_T->SetMarkerSize(3.5); marker_T->Draw("same");
   TMarker *marker_B = new TMarker(x_min,  y_low,  20); marker_B->SetMarkerColor(kGreen); marker_B->SetMarkerSize(3.5); marker_B->Draw("same");

   TString txtname, cent, anotherprefix = "FA_", txtname_prefix;
   if (my_case == 1) txtname = "nominal";
   if (my_case == 2) txtname = "tnpU";
   if (my_case == 3) txtname = "tnpD";
   if (my_case == 4) txtname = "acoup";
   if (my_case == 5) txtname = "acodown";
   if (my_case == 6) txtname = "nominal_no_bk_sub";
   if (my_case == 7) txtname = "nominal_range";
   if (my_case == 8) txtname = ispp ? "1D_pT" : "HF_up";
   if (my_case == 9) txtname = "HF_down";

   if (!ispp) cent = Form("_%.1f-%.1f", this->cenlowlimit[iteration], this->cenhighlimit[iteration]);
   else       cent = Form("_%i", iteration);

   txtname_prefix = ispp ? "pp_" : "PbPb_";

   TString version_prefix;
   if (version == 0) version_prefix = "version_0/";
   if (version == 1) version_prefix = "version_1/";
   if (version == 2) version_prefix = "version_2/";

   const TString out_dir = PP_CHI2_DIR + "zoomin/" + version_prefix;
   gSystem->mkdir(out_dir, kTRUE);
   const TString out_path = out_dir + txtname_prefix + anotherprefix + txtname + cent + ".txt";

   std::ofstream outfile(out_path.Data());
   std::cout << "File name is " << out_path << std::endl;
   outfile << std::fixed << std::setprecision(4);
   outfile << "Local Minimum Bin: (" << binX_min << ", " << binY_min << ")\n";
   outfile << "Region Size: "        << region_size << "x" << region_size << "\n";
   outfile << "X-axis Range: ["      << x_low << ", " << x_high << "]\n";
   outfile << "Y-axis Range: ["      << y_low << ", " << y_high << "]\n";
   outfile.close();
}

// =============================================================================
// Read the zoom-in scan range produced by saveChi2Region on a prior run.
// PbPb variant — keyed by centrality bin.
// =============================================================================
void chisquaretest::readlimit(int type, int cent, int version)
{
   TString version_prefix;
   if (version == 0) version_prefix = "version_0/";
   if (version == 1) version_prefix = "version_1/";
   if (version == 2) version_prefix = "version_2/";

   TString variation[9] = {"nominal", "tnpU", "tnpD", "acoup", "acodown", "nominal_no_bk_sub", "nominal_range", "HF_up", "HF_down"};
   TString filename = PP_CHI2_DIR + "zoomin/" + version_prefix
                      + "PbPb_FA_" + variation[type - 1] + "_"
                      + Form("%.1f-%.1f.txt", this->cenlowlimit[cent], this->cenhighlimit[cent]);

   std::ifstream file(filename.Data());
   if (!file) {
      std::cerr << "[chisquaretest::readlimit] zoom-in file not found: " << filename
                << " — using uninitialized zoom-in range (first iteration)." << std::endl;
      return;
   }

   std::vector<double> ranges(4);
   std::string line;
   while (std::getline(file, line)) {
      std::istringstream iss(line);
      std::string key;
      if      (line.find("X-axis Range:") != std::string::npos) { char ch; iss >> key >> key >> ch >> ranges[0] >> ch >> ranges[1]; }
      else if (line.find("Y-axis Range:") != std::string::npos) { char ch; iss >> key >> key >> ch >> ranges[2] >> ch >> ranges[3]; }
   }
   file.close();

   placeholder_mass_shift_array_low_zoomin  = ranges[0];
   placeholder_mass_shift_array_high_zoomin = ranges[1];
   placeholder_mass_smear_array_low_zoomin  = ranges[2];
   placeholder_mass_smear_array_high_zoomin = ranges[3];
}

// =============================================================================
// pp version (always reads the inclusive index = 22).
// =============================================================================
void chisquaretest::readlimitpp(int type, int version)
{
   TString version_prefix;
   if (version == 0) version_prefix = "version_0/";
   if (version == 1) version_prefix = "version_1/";
   if (version == 2) version_prefix = "version_2/";

   TString variation[8] = {"nominal", "tnpU", "tnpD", "acoup", "acodown", "nominal_no_bk_sub", "nominal_range", "1D_pT"};
   TString filename = PP_CHI2_DIR + "zoomin/" + version_prefix
                      + "pp_FA_" + variation[type - 1] + "_"
                      + Form("%i.txt", 22);

   std::ifstream file(filename.Data());
   if (!file) {
      std::cerr << "[chisquaretest::readlimitpp] zoom-in file not found: " << filename
                << " — using uninitialized zoom-in range (first iteration)." << std::endl;
      return;
   }

   std::vector<double> ranges(4);
   std::string line;
   while (std::getline(file, line)) {
      std::istringstream iss(line);
      std::string key;
      if      (line.find("X-axis Range:") != std::string::npos) { char ch; iss >> key >> key >> ch >> ranges[0] >> ch >> ranges[1]; }
      else if (line.find("Y-axis Range:") != std::string::npos) { char ch; iss >> key >> key >> ch >> ranges[2] >> ch >> ranges[3]; }
   }
   file.close();

   std::cout << "Extracted ranges: [" << ranges[0] << ", " << ranges[1] << ", " << ranges[2] << ", " << ranges[3] << "]" << std::endl;
   placeholder_pp_mass_shift_array_low_zoomin  = ranges[0];
   placeholder_pp_mass_shift_array_high_zoomin = ranges[1];
   placeholder_pp_mass_smear_array_low_zoomin  = ranges[2];
   placeholder_pp_mass_smear_array_high_zoomin = ranges[3];
}

// =============================================================================
// Convert a TH1D to dN/dx by dividing each bin by its width.
// =============================================================================
TH1D *chisquaretest::ConvertToDNdx(TH1D *h2)
{
   if (!h2) {
      std::cerr << "Error: Histogram does not exist!" << std::endl;
      return nullptr;
   }

   TH1D *temp = (TH1D *)h2->Clone();
   int nBins = h2->GetNbinsX();
   for (int bin = 1; bin <= nBins; ++bin) {
      double binContent = h2->GetBinContent(bin);
      double binWidth   = h2->GetBinWidth(bin);
      if (binWidth > 0) {
         temp->SetBinContent(bin, binContent              / binWidth);
         temp->SetBinError  (bin, h2->GetBinError(bin)    / binWidth);
      }
   }
   temp->GetYaxis()->SetTitle("dN/dm");
   std::cout << "Histogram converted to dN/dx." << std::endl;
   return temp;
}

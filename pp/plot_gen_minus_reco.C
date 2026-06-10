// =============================================================================
// plot_gen_minus_reco — STANDALONE PLOTTER (not part of the pipeline)
// =============================================================================
// Plots the per-candidate m_gen − m_reco histograms produced by the two MC
// skims (both gen-matched, nominal fill weights, PbPb inclusive in
// centrality = 0-100% / cent slot 4):
//
//   stage 08  pp/signal_mc.C      → <pp out>/mc_signal.root   : pp_mc_FA_gen_minus_reco
//   stage 02  pbpb/backgrounds.C  → <PbPb out>/mc_signal.root : PbPb_mc_FA_gen_minus_reco
//
// Outputs (under PP_FINAL_DIR + "gen_minus_reco/"):
//   pp_gen_minus_reco.pdf        individual pp canvas with mean / RMS
//   PbPb_gen_minus_reco.pdf      individual PbPb canvas with mean / RMS
//   overlay_gen_minus_reco.pdf   area-normalized pp vs PbPb comparison
//
// Run:  cd pp && root -b -q -l 'plot_gen_minus_reco.C+'
// =============================================================================

#include "paths.h"
#include "io_helpers.h"

#include "Rtypes.h"
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include "TMath.h"

#include <iostream>

// Draw one histogram on its own canvas with mean/RMS annotated, save as PDF.
static void draw_individual(TH1D *h, const TString &label, Color_t color,
                            const TString &out_path)
{
   TCanvas *c = new TCanvas("c_" + label, "", 800, 600);
   h->SetLineColor(color);
   h->SetLineWidth(2);
   h->GetXaxis()->SetTitle("m_{gen} - m_{reco} (GeV)");
   h->GetYaxis()->SetTitle("Weighted candidates / 50 MeV");
   h->Draw("HIST E");

   TLatex tl;
   tl.SetNDC();
   tl.SetTextSize(0.04);
   tl.DrawLatex(0.62, 0.85, label);
   tl.DrawLatex(0.62, 0.79, Form("Mean = %.4f #pm %.4f GeV", h->GetMean(), h->GetMeanError()));
   tl.DrawLatex(0.62, 0.73, Form("RMS  = %.4f #pm %.4f GeV", h->GetRMS(),  h->GetRMSError()));

   io_helpers::ensureParentDir(out_path);
   c->SaveAs(out_path);

   std::cout << "  " << label << ":  mean = " << h->GetMean()
             << " +- " << h->GetMeanError()
             << "   RMS = " << h->GetRMS()
             << " +- " << h->GetRMSError() << std::endl;
}

void plot_gen_minus_reco()
{
   gStyle->SetOptStat(0);

   const char *who = "plot_gen_minus_reco";

   TFile *f_pp   = io_helpers::openOrWarn(PP_OUTPUT_DIR      + "mc_signal.root", who);
   TFile *f_pbpb = io_helpers::openOrWarn(PP_PBPB_OUTPUT_DIR + "mc_signal.root", who);
   if (!f_pp || !f_pbpb) return;

   TH1D *h_pp   = io_helpers::getOrWarn<TH1D>(f_pp,   "pp_mc_FA_gen_minus_reco",   who);
   TH1D *h_pbpb = io_helpers::getOrWarn<TH1D>(f_pbpb, "PbPb_mc_FA_gen_minus_reco", who);
   if (!h_pp || !h_pbpb) return;

   const TString out_dir = PP_FINAL_DIR + "gen_minus_reco/";

   draw_individual(h_pp,   "pp MC",   kBlue + 1, out_dir + "pp_gen_minus_reco.pdf");
   draw_individual(h_pbpb, "PbPb MC", kRed + 1,  out_dir + "PbPb_gen_minus_reco.pdf");

   // --- Area-normalized overlay ----------------------------------------------
   TH1D *n_pp   = (TH1D *)h_pp  ->Clone("n_pp_gen_minus_reco");
   TH1D *n_pbpb = (TH1D *)h_pbpb->Clone("n_pbpb_gen_minus_reco");
   if (n_pp->Integral()   > 0) n_pp  ->Scale(1.0 / n_pp->Integral());
   if (n_pbpb->Integral() > 0) n_pbpb->Scale(1.0 / n_pbpb->Integral());

   TCanvas *c = new TCanvas("c_overlay_gen_minus_reco", "", 800, 600);
   n_pp->SetLineColor(kBlue + 1);
   n_pp->SetLineWidth(2);
   n_pbpb->SetLineColor(kRed + 1);
   n_pbpb->SetLineWidth(2);

   n_pp->GetXaxis()->SetTitle("m_{gen} - m_{reco} (GeV)");
   n_pp->GetYaxis()->SetTitle("Normalized candidates / 50 MeV");
   n_pp->SetMaximum(1.3 * TMath::Max(n_pp->GetMaximum(), n_pbpb->GetMaximum()));

   n_pp->Draw("HIST E");
   n_pbpb->Draw("HIST E SAME");

   TLegend *leg = new TLegend(0.60, 0.68, 0.88, 0.88);
   leg->SetBorderSize(0);
   leg->SetFillStyle(0);
   leg->AddEntry(n_pp,   Form("pp MC (#mu=%.3f, RMS=%.3f)",   h_pp->GetMean(),   h_pp->GetRMS()),   "l");
   leg->AddEntry(n_pbpb, Form("PbPb MC (#mu=%.3f, RMS=%.3f)", h_pbpb->GetMean(), h_pbpb->GetRMS()), "l");
   leg->Draw();

   const TString overlay_path = out_dir + "overlay_gen_minus_reco.pdf";
   io_helpers::ensureParentDir(overlay_path);
   c->SaveAs(overlay_path);

   f_pp->Close();
   f_pbpb->Close();
}

// =============================================================================
// plotting_helper
// =============================================================================
// Merged from ~/ZBoson_18/plotting_helper.h and ~/pp_18/plotting_helper.h.
//
// Both old copies were renamed plotting_helper but had diverged. Audit of the
// call sites showed the pp_18 copy was ~95% dead — only `areanormalize` was
// actually called. The PbPb copy contained every method in active use.
//
// This merged version is therefore the PbPb structure, with two pp tweaks:
//   - areanormalize takes TH1* (not TH1D*) and null-checks its input
//   - cenlowlimit / cenhighlimit use the pp Double_t arrays (canonical bins)
//
// Removed:
//   - acoplot()         — never called from anywhere
//   - setTDRStyle()     — moved to common/tdrStyle.C as a free function
//   - bool isEta param  — analysis is FA only (|eta| < 2.4); the !isEta
//                          branch was the only live one anyway
//   - Heavy module includes (MuonTnP, MCReweight, ptReweightSpectrum) —
//     not used by this class; consumers should include what they need
// =============================================================================
#pragma once

#include "TH1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "THStack.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TPad.h"
#include "TString.h"
#include "Rtypes.h"

#include <iostream>

#include "CMS_lumi.h"
// NOTE: consumers that use CMS_lumi() must also include or load CMS_lumi.C
// for the implementation (ROOT macro convention).

class plotting_helper
{
public:
  plotting_helper() {}

  void areanormalize(TH1 *h_1);
  void areanormalize_TH1(TH1 *h_1);
  void luminormalize(TH1D *h_1, int opt, double weight);
  void compositeplot(TH1D *h_1, TH1D *h_2, TH1D *h_3,
                     TH1D *h_4, TH1D *h_5, TH1D *h_6, int x, int opt);
  void savehistogram(TH1D *h_1, TH1D *h_2, TH1D *h_3, int x, TFile *f1);
  void fixnegativebin(TH1D *h_1);

  double ttbar_XS = 69.0;
  double Wjet_XS  = 21159;
  double DY_XS    = 2010;

  double muLumi   = 1682.8;
  double eLumi    = 1670.7;
  double netLumi  = 1695.6;

  double Nmb = 11775759052;

  float crossSectionModifier = 0.92623216;

  // Canonical 11-element bin index used across the analysis.
  // Entries mix centrality (%) and pT (GeV) cuts depending on `x`:
  //   x = 0..3 : PbPb centrality bins 0-10, 10-20, 20-30, 30-100 (%)
  //   x = 4    : full centrality 0-100 (%)
  //   x = 5..8 : pT bins 0-6.5, 6.5-14.5, 14.5-26.5, 26.5-100 (GeV)
  //   x = 9..10: pT bins 0-15, 15-100 (GeV)
  // Consumers must know which units apply for their `x` before labelling.
  Double_t cenlowlimit[11]  = {0, 10, 20, 30, 0,   0,   6.5, 14.5, 26.5, 0,  15};
  Double_t cenhighlimit[11] = {10, 20, 30, 100, 100, 6.5, 14.5, 26.5, 100, 15, 100};
};

inline void plotting_helper::areanormalize(TH1 *h_1)
{
  if (h_1 == nullptr) return;
  double normalization_factor = h_1->Integral("width");
  h_1->Scale(1.0 / normalization_factor);
}

inline void plotting_helper::areanormalize_TH1(TH1 *h_1)
{
  double normalization_factor = h_1->Integral("width");
  h_1->Scale(1.0 / normalization_factor);
}

inline void plotting_helper::luminormalize(TH1D *h_1, int opt, double weight)
{
  // opt 1 == DY, opt 2 == W, opt 3 == TT
  if (opt == 1) h_1->Scale(DY_XS    * crossSectionModifier / weight);
  if (opt == 2) h_1->Scale(Wjet_XS  * crossSectionModifier / weight);
  if (opt == 3) h_1->Scale(ttbar_XS * crossSectionModifier / weight);
}

inline void plotting_helper::compositeplot(TH1D *h_1, TH1D *h_2, TH1D *h_3,
                                           TH1D *h_4, TH1D *h_5, TH1D *h_6,
                                           int x, int opt)
{
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  TCanvas *c1 = new TCanvas("", "", 800, 800);
  c1->SetLogy();
  c1->cd();
  c1->SetFrameLineWidth(3);
  c1->SetTicks(1, 1);

  h_1->SetMarkerStyle(20);
  h_1->SetMarkerSize(0.5);
  h_1->SetMarkerColor(kRed);

  h_2->SetFillColor(kOrange + 1);
  h_3->SetFillColor(kBlue);
  h_4->SetFillColor(kGreen);
  h_5->SetFillColor(kMagenta + 2);
  h_6->SetFillColor(kGray);

  h_2->SetOption("HIST");
  h_3->SetOption("HIST");
  h_4->SetOption("HIST");
  h_5->SetOption("HIST");
  h_6->SetOption("HIST");

  int nbins = h_1->GetNbinsX();
  for (int i = 1; i <= nbins; i++) {
    if (h_2->GetBinContent(i) < 0) std::cout << "Negative in h_2!" << std::endl;
    if (h_3->GetBinContent(i) < 0) std::cout << "Negative in h_3!" << std::endl;
    if (h_4->GetBinContent(i) < 0) std::cout << "Negative in h_4!" << std::endl;
    if (h_5->GetBinContent(i) < 0) std::cout << "Negative in h_5!" << std::endl;
    if (h_6->GetBinContent(i) < 0) std::cout << "Negative in h_6!" << std::endl;
  }

  TLegend *legend = new TLegend(0.66, 0.7, 0.93, 0.93);
  legend->SetTextSize(0.03);
  legend->SetTextFont(42);
  legend->SetFillColorAlpha(kWhite, 0);
  // %g handles both the integer-valued centrality bins (0, 10, 20, 30, 100)
  // and the half-integer pT bins (6.5, 14.5, 26.5) cleanly.
  legend->AddEntry(h_1, Form("Data-EM (%g-%g)", cenlowlimit[x], cenhighlimit[x]), "p");
  legend->AddEntry(h_2, "Z \\rightarrow \\mu^{+} \\mu^{-}", "f");
  legend->AddEntry(h_3, "Same_sign(QCD)", "f");
  legend->AddEntry(h_4, "Z \\rightarrow \\tau^{+} \\tau^{-}", "f");
  legend->AddEntry(h_5, "W^{\\pm}", "f");
  legend->AddEntry(h_6, "t\\bar{t}", "f");

  THStack *s1 = new THStack("s1", "");
  s1->SetTitle("");
  s1->SetMinimum(1e-5);
  s1->SetMaximum(2e-1);
  s1->Add(h_6, "HIST");
  s1->Add(h_5, "HIST");
  s1->Add(h_4, "HIST");
  s1->Add(h_3, "HIST");
  s1->Add(h_2, "HIST");
  s1->Draw("");
  s1->GetXaxis()->SetTitle("m_{#mu^{+}#mu^{-}} (GeV)");
  s1->GetXaxis()->CenterTitle();
  s1->GetYaxis()->SetTitle("Events / 4.0 GeV");
  s1->GetYaxis()->CenterTitle();
  s1->GetXaxis()->SetTitleSize(0.045);
  s1->GetYaxis()->SetTitleSize(0.045);
  gPad->Update();
  legend->Draw("SAME");
  h_1->Draw("SAME");

  CMS_lumi(c1, 13, 10);

  // FA-only save paths. `opt` selects the systematic variant.
  // (Was previously gated on `!isEta`; isEta branch was dead.)
  if (opt == 1) c1->SaveAs(Form("./newcomposite/FA/nominal/composite_%i.png",   x));
  if (opt == 2) c1->SaveAs(Form("./newcomposite/FA/tnpU/composite_%i.pdf",      x));
  if (opt == 3) c1->SaveAs(Form("./newcomposite/FA/tnpD/composite_%i.pdf",      x));
  if (opt == 4) c1->SaveAs(Form("./newcomposite/FA/acoup/composite_%i.pdf",     x));
  if (opt == 5) c1->SaveAs(Form("./newcomposite/FA/acodown/composite_%i.pdf",   x));
  if (opt == 6) c1->SaveAs(Form("./newcomposite/FA/massrange/composite_%i.pdf", x));
  if (opt == 7) c1->SaveAs(Form("./newcomposite/FA/HFup/composite_%i.pdf",      x));
  if (opt == 8) c1->SaveAs(Form("./newcomposite/FA/HFdown/composite_%i.pdf",    x));
}

inline void plotting_helper::savehistogram(TH1D *h_1, TH1D *h_2, TH1D *h_3, int x, TFile *f1)
{
  f1->cd();
  h_1->Write(Form("Normalized_mc_%i",    x), 2);
  h_2->Write(Form("Normalized_data_%i",  x), 2);
  h_3->Write(Form("Normalized_mc_bk_%i", x), 2);
}

inline void plotting_helper::fixnegativebin(TH1D *h1)
{
  for (int bin = 1; bin <= h1->GetNbinsX(); ++bin) {
    if (h1->GetBinContent(bin) < 0) {
      h1->SetBinContent(bin, 0);
      h1->SetBinError(bin, 0);
    }
  }
}

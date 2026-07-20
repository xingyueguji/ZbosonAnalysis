// =============================================================================
// pp/systematics.C — stage 14 driver
// =============================================================================
// Walkthrough stage 14. Two halves, folded into one file:
//
//   get_systematic(version)     — was ~/pp_18/get_systematic.C
//   get_systematic_stack()      — was ~/pp_18/get_systematic_stack.C
//
// The walkthrough used to invoke both .C files in sequence; the driver
// `systematics(version)` at the bottom does the same in one ACLiC build.
//
// Path changes vs originals:
//   - input  All_plots_version_<v>.root from PP_CHI2_DIR (was ./)
//   - output PNGs  → PP_FINAL_DIR + "systematic/..."
//   - output ROOT  → PP_FINAL_DIR + "nominal_syst_tgraph.root"
//
// Presence checks via io_helpers::openOrWarn / getOrWarn (no nullptr deref).
// =============================================================================

#include "TFile.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TVirtualPad.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"
#include "TError.h"
#include "TROOT.h"

#include "TGraphErrors.h"
#include "TH1D.h"
#include "TF1.h"
#include "THStack.h"
#include "TMultiGraph.h"

#include "TBox.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TMarker.h"
#include "TPaveText.h"

#include "TMath.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "../common/tdrStyle.C"
#include "../common/CMS_lumi.C"
#include "paths.h"
#include "io_helpers.h"

void cosmetic(TGraphErrors *g1, TGraphErrors *g2, TGraphErrors *g3, TGraphErrors *g4, TGraphErrors *g5, TGraphErrors *g6, TGraphErrors *g7, TGraphErrors *g8, TGraphErrors *g9, TGraphErrors *g10, bool isdM, bool isdiff = false)
{
    const double scale = sqrt(2.30); // Δχ²=2.30 (68% 2-d.o.f.) contour → 1σ marginal

    auto reduceErrors = [&](TGraphErrors *g)
    {
        if (!g)
            return;
        for (int i = 0; i < g->GetN(); ++i)
        {
            double x, y;
            g->GetPoint(i, x, y);
            double ex = g->GetErrorX(i);
            double ey = g->GetErrorY(i);
            g->SetPointError(i, ex, ey / scale);
        }
    };

    reduceErrors(g1);
    reduceErrors(g2);
    reduceErrors(g3);
    reduceErrors(g4);
    reduceErrors(g5);
    reduceErrors(g6);
    reduceErrors(g7);
    reduceErrors(g8);
    reduceErrors(g9);
    reduceErrors(g10);

    g1->SetMarkerStyle(20); // Circle marker
    g1->SetMarkerSize(1.2);
    g1->SetLineWidth(2);
    g1->SetLineColor(kBlack);
    g1->SetMarkerColor(kBlack);
    g1->SetTitle("");
    if (!isdiff)
    {
        if (isdM)
        {
            g1->GetYaxis()->SetTitle("#DeltaM = M - M_{PDG} (GeV)");
        }
        else
        {
            g1->GetYaxis()->SetTitle("#Delta#Gamma = #Gamma - #Gamma_{PDG} (GeV)");
        }
    }
    else
    {
        if (isdM)
        {
            g1->GetYaxis()->SetTitle("#DeltaM = M_{HI} - M_{pp} (GeV)");
        }
        else
        {
            g1->GetYaxis()->SetTitle("#Delta#Gamma = #Gamma_{HI} - #Gamma_{pp} (GeV)");
        }
    }

    g1->GetXaxis()->SetTitle("Centrality");

    g1->GetXaxis()->SetLimits(0.5, 6.5);
    g1->GetXaxis()->SetRangeUser(0.5, 6.5);
    g1->GetXaxis()->SetNdivisions(6, 0, 0, kFALSE);

    if (isdiff)
    {
        g1->GetXaxis()->SetLimits(0.5, 5.5);
        g1->GetXaxis()->SetRangeUser(0.5, 5.5);
        g1->GetXaxis()->SetNdivisions(5, 0, 0, kFALSE);
    }
    g1->GetXaxis()->SetLabelSize(0);

    g1->GetXaxis()->ChangeLabel(1, 0, 0.04, 11, -1, -1, " 0-100%");
    g1->GetXaxis()->ChangeLabel(2, 0, 0.04, 11, -1, -1, "  0-10%");
    g1->GetXaxis()->ChangeLabel(3, 0, 0.04, 11, -1, -1, " 10-20%");
    g1->GetXaxis()->ChangeLabel(4, 0, 0.04, 11, -1, -1, " 20-30%");
    g1->GetXaxis()->ChangeLabel(5, 0, 0.04, 11, -1, -1, " 30-100%");
    g1->GetXaxis()->ChangeLabel(6, 0, 0.04, 11, -1, -1, "    pp");

    if (isdiff)
    {
        g1->GetXaxis()->ChangeLabel(1, 0, 0.04, 11, -1, -1, "  0-100%");
        g1->GetXaxis()->ChangeLabel(2, 0, 0.04, 11, -1, -1, "   0-10%");
        g1->GetXaxis()->ChangeLabel(3, 0, 0.04, 11, -1, -1, "  10-20%");
        g1->GetXaxis()->ChangeLabel(4, 0, 0.04, 11, -1, -1, "  20-30%");
        g1->GetXaxis()->ChangeLabel(5, 0, 0.04, 11, -1, -1, " 30-100%");
    }
    g1->GetXaxis()->SetLabelOffset(0.03);

    g2->SetMarkerStyle(21); // Square marker
    g2->SetMarkerSize(1.2);
    g2->SetLineWidth(2);
    g2->SetLineColor(kRed);
    g2->SetMarkerColor(kRed);

    g3->SetMarkerStyle(24); // Triangle marker
    g3->SetMarkerSize(1.2);
    g3->SetLineWidth(2);
    g3->SetLineColor(kBlue);
    g3->SetMarkerColor(kBlue);

    g4->SetMarkerStyle(25); // Cross marker
    g4->SetMarkerSize(1.2);
    g4->SetLineWidth(2);
    g4->SetLineColor(kGreen + 2);
    g4->SetMarkerColor(kGreen + 2);

    g5->SetMarkerStyle(33); // Star marker
    g5->SetMarkerSize(1.4);
    g5->SetLineWidth(2);
    g5->SetLineColor(kMagenta);
    g5->SetMarkerColor(kMagenta);

    g6->SetMarkerStyle(28);
    g6->SetMarkerSize(1.4);
    g6->SetLineWidth(2);
    g6->SetLineColor(kGray + 2);
    g6->SetMarkerColor(kGray + 2);

    g7->SetMarkerStyle(29);
    g7->SetMarkerSize(1.4);
    g7->SetLineWidth(2);
    g7->SetLineColor(kOrange + 7);
    g7->SetMarkerColor(kOrange + 7);

    g8->SetMarkerStyle(32);
    g8->SetMarkerSize(1.4);
    g8->SetLineWidth(2);
    g8->SetLineColor(kCyan);
    g8->SetMarkerColor(kCyan);

    g9->SetMarkerStyle(32);
    g9->SetMarkerSize(1.4);
    g9->SetLineWidth(2);
    g9->SetLineColor(kGray + 2);
    g9->SetMarkerColor(kGray + 2);

    g10->SetMarkerStyle(32);
    g10->SetMarkerSize(1.4);
    g10->SetLineWidth(2);
    g10->SetLineColor(kBrownCyan);
    g10->SetMarkerColor(kBrownCyan);

    // Define small shifts for each graph
    double shift2 = 0.075;  // Small right shift for g2
    double shift3 = -0.075; // Slightly more shift for g3
    double shift4 = 0.15;   // More shift for g4
    double shift5 = -0.15;  // Largest shift for g5
    double shift7 = -0.225; // 6
    double shift6 = 0.225;  // 7
    double shift8 = 0.3;
    double shift9 = -0.3;
    double shift10 = 0.375;

    // Function to apply X shifts to a TGraphErrors
    auto shiftX = [](TGraphErrors *g, double shift)
    {
        for (int i = 0; i < g->GetN(); i++)
        {
            double x, y;
            g->GetPoint(i, x, y);
            g->SetPoint(i, x + shift, y); // Apply shift
        }
    };

    // Apply shifts to g2, g3, g4, g5
    shiftX(g2, shift2);
    shiftX(g3, shift3);
    shiftX(g4, shift4);
    shiftX(g5, shift5);
    shiftX(g6, shift6);
    shiftX(g7, shift7);
    shiftX(g8, shift8);
    shiftX(g9, shift9);
    shiftX(g10, shift10);
}

void cosmeticpp(TGraphErrors *g1, TGraphErrors *g2, TGraphErrors *g3, TGraphErrors *g4, TGraphErrors *g5, TGraphErrors *g6, TGraphErrors *g7, TGraphErrors *g8, bool isdM)
{
    g1->SetMarkerStyle(20); // Circle marker
    g1->SetMarkerSize(1.2);
    g1->SetLineWidth(2);
    g1->SetLineColor(kBlack);
    g1->SetMarkerColor(kBlack);
    g1->SetTitle("");
    g1->GetYaxis()->SetTitleOffset(0.7);

    if (isdM)
    {
        g1->GetYaxis()->SetTitle("#DeltaM = M - M_{PDG} (GeV)");
    }
    else
    {
        g1->GetYaxis()->SetTitle("#Delta#Gamma = #Gamma - #Gamma_{PDG} (GeV)");
    }
    g1->GetXaxis()->SetTitle("Period");
    g1->GetXaxis()->SetLimits(0.5, 22.5);
    g1->GetXaxis()->SetRangeUser(0.5, 22.5);
    g1->GetXaxis()->SetNdivisions(22, 0, 0, kFALSE);
    g1->GetXaxis()->SetLabelSize(0);

    for (int i = 1; i <= 22; i++)
    {
        if (i == 22)
            g1->GetXaxis()->ChangeLabel(i, 0, 0.04, 11, -1, -1, " All");
        else if (i >= 10)
        {
            g1->GetXaxis()->ChangeLabel(i, 0, 0.04, 11, -1, -1, Form("  %i", i));
        }
        else
            g1->GetXaxis()->ChangeLabel(i, 0, 0.04, 11, -1, -1, Form("   %i", i));
    }

    g1->GetXaxis()->SetLabelOffset(0.03);

    g2->SetMarkerStyle(21); // Square marker
    g2->SetMarkerSize(1.2);
    g2->SetLineWidth(2);
    g2->SetLineColor(kRed);
    g2->SetMarkerColor(kRed);

    g3->SetMarkerStyle(24); // Triangle marker
    g3->SetMarkerSize(1.2);
    g3->SetLineWidth(2);
    g3->SetLineColor(kBlue);
    g3->SetMarkerColor(kBlue);

    g4->SetMarkerStyle(25); // Cross marker
    g4->SetMarkerSize(1.2);
    g4->SetLineWidth(2);
    g4->SetLineColor(kGreen + 2);
    g4->SetMarkerColor(kGreen + 2);

    g5->SetMarkerStyle(33); // Star marker
    g5->SetMarkerSize(1.4);
    g5->SetLineWidth(2);
    g5->SetLineColor(kMagenta);
    g5->SetMarkerColor(kMagenta);

    g6->SetMarkerStyle(28);
    g6->SetMarkerSize(1.4);
    g6->SetLineWidth(2);
    g6->SetLineColor(kGray + 2);
    g6->SetMarkerColor(kGray + 2);

    g7->SetMarkerStyle(29);
    g7->SetMarkerSize(1.4);
    g7->SetLineWidth(2);
    g7->SetLineColor(kOrange + 7);
    g7->SetMarkerColor(kOrange + 7);

    g8->SetMarkerStyle(32);
    g8->SetMarkerSize(1.4);
    g8->SetLineWidth(2);
    g8->SetLineColor(kBrownCyan);
    g8->SetMarkerColor(kBrownCyan);

    // Define small shifts for each graph
    double shift2 = 0.1;  // Small right shift for g2
    double shift3 = -0.1; // Slightly more shift for g3
    double shift4 = 0.2;  // More shift for g4
    double shift5 = -0.2; // Largest shift for g5
    double shift7 = -0.3;
    double shift6 = 0.3;
    double shift8 = 0.4;

    // Function to apply X shifts to a TGraphErrors
    auto shiftX = [](TGraphErrors *g, double shift)
    {
        for (int i = 0; i < g->GetN(); i++)
        {
            double x, y;
            g->GetPoint(i, x, y);
            g->SetPoint(i, x + shift, y); // Apply shift
        }
    };

    // Apply shifts to g2, g3, g4, g5
    shiftX(g2, shift2);
    shiftX(g3, shift3);
    shiftX(g4, shift4);
    shiftX(g5, shift5);
    shiftX(g6, shift6);
    shiftX(g7, shift7);
    shiftX(g8, shift8);
}

TGraphErrors *mergeGraphs(TGraphErrors *g1, TGraphErrors *g2)
{
    if (!g1 || g1->GetN() == 0 || !g2 || g2->GetN() == 0)
        return nullptr;

    int n1 = g1->GetN(); // Number of points in g1

    // Create a new TGraphErrors to store the merged result
    TGraphErrors *g_merged = new TGraphErrors();

    // Copy all points from g1
    for (int i = 0; i < n1; i++)
    {
        double x, y;
        g1->GetPoint(i, x, y);
        double ex = g1->GetErrorX(i);
        double ey = g1->GetErrorY(i);

        g_merged->SetPoint(i, x, y);
        g_merged->SetPointError(i, ex, ey);
    }

    // Get the last point from g2 and attach it to g1, setting x = 6
    int n2 = g2->GetN();
    double last_x, last_y;
    g2->GetPoint(n2 - 1, last_x, last_y);
    double ex_last = g2->GetErrorX(n2 - 1);
    double ey_last = g2->GetErrorY(n2 - 1);

    // Add the last point from g2 with x = 6
    g_merged->SetPoint(n1, 6, last_y);
    g_merged->SetPointError(n1, ex_last, ey_last);

    return g_merged;
}
void draw(TCanvas *c1, TGraphErrors *g1, TGraphErrors *g2, TGraphErrors *g3, TGraphErrors *g4, TGraphErrors *g5, TGraphErrors *g6, TGraphErrors *g7, TGraphErrors *g8, TGraphErrors *g9, TGraphErrors *g10, bool isdM, bool iseta)
{
    c1->cd();
    gPad->SetFrameLineWidth(3);

    if (isdM)
        g1->GetYaxis()->SetRangeUser(-0.4, 0.25);
    if (!isdM)
        g1->GetYaxis()->SetRangeUser(-0.5, 1.0);

    g1->Draw("AP");
    g2->Draw("P SAME");
    g3->Draw("P SAME");
    g4->Draw("P SAME");
    g5->Draw("P SAME");
    g6->Draw("P SAME");
    g7->Draw("P SAME");
    if (g8 != nullptr && g9 != nullptr)
    {
        g8->Draw("P SAME");
        g9->Draw("P SAME");
    }
    if (g10 != nullptr)
    {
        g10->Draw("P SAME");
    }

    TLegend *legend = new TLegend(0.2, 0.6, 0.5, 0.9);
    legend->AddEntry(g1, "Nominal", "PL");
    legend->AddEntry(g2, "tnpU", "PL");
    legend->AddEntry(g3, "tnpD", "PL");
    legend->AddEntry(g4, "acoup", "PL");
    legend->AddEntry(g6, "bk_off", "PL");
    legend->AddEntry(g5, "acodown", "PL");
    legend->AddEntry(g7, "nominal range", "PL");
    if (g8 != nullptr && g9 != nullptr)
    {
        legend->AddEntry(g8, "HF up", "PL");
        legend->AddEntry(g9, "HF down", "PL");
    }
    if (g10 != nullptr)
    {
        legend->AddEntry(g10, "1D_pT", "PL");
    }

    legend->SetTextSize(0.03);              // Set text size
    legend->SetTextFont(42);                // Use a modern, clean font
    legend->SetBorderSize(0);               // Set border size (0 for no border)
    legend->SetLineColor(kBlack);           // Border color (if any)
    legend->SetLineWidth(0);                // Border line width
    legend->SetFillColorAlpha(kWhite, 0.1); // Background color with transparency
    legend->Draw("SAME");

    TPaveText *pave = new TPaveText(0.65, 0.8, 0.88, 0.85, "NDC"); // Normalized coordinates
    pave->SetFillColor(0);                                         // Transparent background
    pave->SetBorderSize(0);                                        // No border
    pave->SetTextSize(0.04);                                       // Adjust text size
    pave->SetTextFont(42);                                         // CMS-like font
    if (iseta)
        pave->AddText("|#eta| < 1");
    if (!iseta)
        pave->AddText("|#eta| < 2.4");
    pave->Draw("same");
}
void drawdiff(TCanvas *c1, TGraphErrors *g1, TGraphErrors *g2, TGraphErrors *g3, TGraphErrors *g4, TGraphErrors *g5, TGraphErrors *g6, TGraphErrors *g7, TGraphErrors *g8, TGraphErrors *g9, TGraphErrors *g10, bool isdM, bool iseta)
{
    c1->cd();
    gPad->SetFrameLineWidth(3);

    /*if (isdM && !iseta)
        g1->GetYaxis()->SetRangeUser(-0.28, 0.1);
    if (isdM && iseta)
        g1->GetYaxis()->SetRangeUser(-0.4, 0.08);
    if (!isdM && !iseta)
        g1->GetYaxis()->SetRangeUser(-0.5, 0.8);
    if (!isdM && iseta)
        g1->GetYaxis()->SetRangeUser(-0.25, 0.6);*/

    if (isdM)
        g1->GetYaxis()->SetRangeUser(-0.4, 0.25);
    if (!isdM)
        g1->GetYaxis()->SetRangeUser(-0.5, 1.0);

    g1->Draw("AP");
    g2->Draw("P SAME");
    g3->Draw("P SAME");
    g4->Draw("P SAME");
    g5->Draw("P SAME");
    g6->Draw("P SAME");
    g7->Draw("P SAME");
    if (g8 != nullptr && g9 != nullptr)
    {
        g8->Draw("P SAME");
        g9->Draw("P SAME");
    }
    if (g10 != nullptr)
    {
        g10->Draw("P SAME");
    }

    TLegend *legend = new TLegend(0.2, 0.6, 0.5, 0.9);
    legend->AddEntry(g1, "Nominal", "PL");
    legend->AddEntry(g2, "tnpU", "PL");
    legend->AddEntry(g3, "tnpD", "PL");
    legend->AddEntry(g4, "acoup", "PL");
    legend->AddEntry(g6, "bk_off", "PL");
    legend->AddEntry(g5, "acodown", "PL");
    legend->AddEntry(g7, "nominal range", "PL");
    if (g8 != nullptr && g9 != nullptr)
    {
        legend->AddEntry(g8, "HF up", "PL");
        legend->AddEntry(g9, "HF down", "PL");
    }
    if (g10 != nullptr)
    {
        legend->AddEntry(g10, "1D_pT", "PL");
    }

    legend->SetTextSize(0.03);              // Set text size
    legend->SetTextFont(42);                // Use a modern, clean font
    legend->SetBorderSize(0);               // Set border size (0 for no border)
    legend->SetLineColor(kBlack);           // Border color (if any)
    legend->SetLineWidth(0);                // Border line width
    legend->SetFillColorAlpha(kWhite, 0.1); // Background color with transparency
    legend->Draw("SAME");

    TPaveText *pave = new TPaveText(0.65, 0.8, 0.88, 0.85, "NDC"); // Normalized coordinates
    pave->SetFillColor(0);                                         // Transparent background
    pave->SetBorderSize(0);                                        // No border
    pave->SetTextSize(0.04);                                       // Adjust text size
    pave->SetTextFont(42);                                         // CMS-like font
    if (iseta)
        pave->AddText("|#eta| < 1");
    if (!iseta)
        pave->AddText("|#eta| < 2.4");
    pave->Draw("same");
}

TGraphErrors *getdiffplot(TGraphErrors *HI_PP, int typeofsystematic = 0)
{
    // 1 = nominal, 2 = tnpU, 3 = tnpD, 4 = acoon, 5 = nominal_no_bk, 6 = uniform_rebin, 7 = massrange

    int nPoints = 5;
    double xVals[nPoints], yVals[nPoints], xErrs[nPoints], yErrs[nPoints];

    double x_last, y_last, err_x_last, err_y_last;
    HI_PP->GetPoint(5, x_last, y_last);
    err_x_last = HI_PP->GetErrorX(5);
    err_y_last = HI_PP->GetErrorY(5);

    for (int i = 0; i < nPoints; ++i)
    {
        double x, y, err_x, err_y;
        HI_PP->GetPoint(i, x, y);
        err_x = HI_PP->GetErrorX(i);
        err_y = HI_PP->GetErrorY(i);

        xVals[i] = x;
        yVals[i] = y - y_last;

        yErrs[i] = sqrt(err_y * err_y + err_y_last * err_y_last); // Quadratic sum
        xErrs[i] = err_x;
    }
    TGraphErrors *g_diff = new TGraphErrors(nPoints, xVals, yVals, xErrs, yErrs);
    return g_diff;
}

void get_systematic(int version = 2)
{
    setTDRStyle();

    TFile *f1 = io_helpers::openOrWarn(PP_CHI2_DIR + Form("All_plots_version_%d.root", version),
                                       "get_systematic f1");
    if (!f1) {
        std::cerr << "[get_systematic] FATAL: cannot find chi2 summary file; "
                     "run stage 12 first. Skipping." << std::endl;
        return;
    }

    TGraphErrors *HI_dM_chi2_raw_nominal = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_nominal");
    TGraphErrors *HI_dM_chi2_raw_tnpU = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_tnpU");
    TGraphErrors *HI_dM_chi2_raw_tnpD = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_tnpD");
    TGraphErrors *HI_dM_chi2_raw_acoup = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_acoup");
    TGraphErrors *HI_dM_chi2_raw_acodown = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_acodown");
    TGraphErrors *HI_dM_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_nominal_no_bk");
    TGraphErrors *HI_dM_chi2_raw_nominal_uniform_rebin = nullptr;
    TGraphErrors *HI_dM_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_nominal_mass_range");
    TGraphErrors *HI_dM_chi2_raw_HF_up = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_HF_up");
    TGraphErrors *HI_dM_chi2_raw_HF_down = (TGraphErrors *)f1->Get("HI_dM_chi2_raw_HF_down");

    TGraphErrors *HI_dWidth_chi2_raw_nominal = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_nominal");
    TGraphErrors *HI_dWidth_chi2_raw_tnpU = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_tnpU");
    TGraphErrors *HI_dWidth_chi2_raw_tnpD = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_tnpD");
    TGraphErrors *HI_dWidth_chi2_raw_acoup = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_acoup");
    TGraphErrors *HI_dWidth_chi2_raw_acodown = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_acodown");
    TGraphErrors *HI_dWidth_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_nominal_no_bk");
    TGraphErrors *HI_dWidth_chi2_raw_nominal_uniform_rebin = nullptr;
    TGraphErrors *HI_dWidth_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_nominal_mass_range");
    TGraphErrors *HI_dWidth_chi2_raw_HF_up = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_HF_up");
    TGraphErrors *HI_dWidth_chi2_raw_HF_down = (TGraphErrors *)f1->Get("HI_dWidth_chi2_raw_HF_down");

    TGraphErrors *pp_dM_chi2_raw_nominal = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_nominal");
    TGraphErrors *pp_dM_chi2_raw_tnpU = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_tnpU");
    TGraphErrors *pp_dM_chi2_raw_tnpD = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_tnpD");
    TGraphErrors *pp_dM_chi2_raw_acoup = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_acoup");
    TGraphErrors *pp_dM_chi2_raw_acodown = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_acodown");
    TGraphErrors *pp_dM_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_nominal_no_bk");
    TGraphErrors *pp_dM_chi2_raw_nominal_uniform_rebin = nullptr;
    TGraphErrors *pp_dM_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_nominal_mass_range");
    TGraphErrors *pp_dM_chi2_raw_nominal_1D_pT = (TGraphErrors *)f1->Get("pp_dM_chi2_raw_nominal_1D_pT");

    TGraphErrors *pp_dWidth_chi2_raw_nominal = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_nominal");
    TGraphErrors *pp_dWidth_chi2_raw_tnpU = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_tnpU");
    TGraphErrors *pp_dWidth_chi2_raw_tnpD = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_tnpD");
    TGraphErrors *pp_dWidth_chi2_raw_acoup = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_acoup");
    TGraphErrors *pp_dWidth_chi2_raw_acodown = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_acodown");
    TGraphErrors *pp_dWidth_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_nominal_no_bk");
    TGraphErrors *pp_dWidth_chi2_raw_nominal_uniform_rebin = nullptr;
    TGraphErrors *pp_dWidth_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_nominal_mass_range");
    TGraphErrors *pp_dWidth_chi2_raw_nominal_1D_pT = (TGraphErrors *)f1->Get("pp_dWidth_chi2_raw_nominal_1D_pT");

    TCanvas *c_FA_dM = new TCanvas("c_FA_dM", "", 800, 800);
    TCanvas *c_FA_dW = new TCanvas("c_FA_dW", "", 800, 800);

    TCanvas *c_FA_dM_diff = new TCanvas("c_FA_dM_diff", "", 800, 800);
    TCanvas *c_FA_dW_diff = new TCanvas("c_FA_dW_diff", "", 800, 800);

    TCanvas *c_pp_FA_dM = new TCanvas("c_pp_FA_dM", "", 1200, 800);
    TCanvas *c_pp_FA_dW = new TCanvas("c_pp_FA_dW", "", 1200, 800);

    c_pp_FA_dM->SetLeftMargin(0.12);
    c_pp_FA_dW->SetLeftMargin(0.12);

    // dM, FA, HI
    TGraphErrors *HI_pp_dM_chi2_raw_nominal = mergeGraphs(HI_dM_chi2_raw_nominal, pp_dM_chi2_raw_nominal);
    TGraphErrors *HI_pp_dM_chi2_raw_tnpU = mergeGraphs(HI_dM_chi2_raw_tnpU, pp_dM_chi2_raw_tnpU);
    TGraphErrors *HI_pp_dM_chi2_raw_tnpD = mergeGraphs(HI_dM_chi2_raw_tnpD, pp_dM_chi2_raw_tnpD);
    TGraphErrors *HI_pp_dM_chi2_raw_acoup = mergeGraphs(HI_dM_chi2_raw_acoup, pp_dM_chi2_raw_acoup);
    TGraphErrors *HI_pp_dM_chi2_raw_acodown = mergeGraphs(HI_dM_chi2_raw_acodown, pp_dM_chi2_raw_acodown);
    TGraphErrors *HI_pp_dM_chi2_raw_nominal_no_bk = mergeGraphs(HI_dM_chi2_raw_nominal_no_bk, pp_dM_chi2_raw_nominal_no_bk);
    TGraphErrors *HI_pp_dM_chi2_raw_nominal_mass_range = mergeGraphs(HI_dM_chi2_raw_nominal_mass_range, pp_dM_chi2_raw_nominal_mass_range);
    TGraphErrors *HI_pp_dM_chi2_raw_HF_up = mergeGraphs(HI_dM_chi2_raw_HF_up, pp_dM_chi2_raw_nominal);
    TGraphErrors *HI_pp_dM_chi2_raw_HF_down = mergeGraphs(HI_dM_chi2_raw_HF_down, pp_dM_chi2_raw_nominal);
    TGraphErrors *HI_pp_dM_chi2_raw_1D_pT = mergeGraphs(HI_dM_chi2_raw_nominal, pp_dM_chi2_raw_nominal_1D_pT);

    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal = getdiffplot(HI_pp_dM_chi2_raw_nominal);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_tnpU = getdiffplot(HI_pp_dM_chi2_raw_tnpU);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_tnpD = getdiffplot(HI_pp_dM_chi2_raw_tnpD);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_acoup = getdiffplot(HI_pp_dM_chi2_raw_acoup);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_acodown = getdiffplot(HI_pp_dM_chi2_raw_acodown);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal_no_bk = getdiffplot(HI_pp_dM_chi2_raw_nominal_no_bk);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal_mass_range = getdiffplot(HI_pp_dM_chi2_raw_nominal_mass_range);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_HF_up = getdiffplot(HI_pp_dM_chi2_raw_HF_up);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_HF_down = getdiffplot(HI_pp_dM_chi2_raw_HF_down);
    TGraphErrors *HI_sub_pp_dM_chi2_raw_1D_pT = getdiffplot(HI_pp_dM_chi2_raw_1D_pT);

    cosmetic(HI_pp_dM_chi2_raw_nominal, HI_pp_dM_chi2_raw_tnpU, HI_pp_dM_chi2_raw_tnpD, HI_pp_dM_chi2_raw_acoup, HI_pp_dM_chi2_raw_acodown, HI_pp_dM_chi2_raw_nominal_no_bk,
             HI_pp_dM_chi2_raw_nominal_mass_range, HI_pp_dM_chi2_raw_HF_up, HI_pp_dM_chi2_raw_HF_down, HI_pp_dM_chi2_raw_1D_pT, 1);

    draw(c_FA_dM, HI_pp_dM_chi2_raw_nominal, HI_pp_dM_chi2_raw_tnpU, HI_pp_dM_chi2_raw_tnpD, HI_pp_dM_chi2_raw_acoup, HI_pp_dM_chi2_raw_acodown, HI_pp_dM_chi2_raw_nominal_no_bk,
         HI_pp_dM_chi2_raw_nominal_mass_range, HI_pp_dM_chi2_raw_HF_up, HI_pp_dM_chi2_raw_HF_down, HI_pp_dM_chi2_raw_1D_pT, 1, 0);

    cosmetic(HI_sub_pp_dM_chi2_raw_nominal, HI_sub_pp_dM_chi2_raw_tnpU, HI_sub_pp_dM_chi2_raw_tnpD, HI_sub_pp_dM_chi2_raw_acoup, HI_sub_pp_dM_chi2_raw_acodown, HI_sub_pp_dM_chi2_raw_nominal_no_bk,
             HI_sub_pp_dM_chi2_raw_nominal_mass_range, HI_sub_pp_dM_chi2_raw_HF_up, HI_sub_pp_dM_chi2_raw_HF_down, HI_sub_pp_dM_chi2_raw_1D_pT, 1, 1);

    drawdiff(c_FA_dM_diff, HI_sub_pp_dM_chi2_raw_nominal, HI_sub_pp_dM_chi2_raw_tnpU, HI_sub_pp_dM_chi2_raw_tnpD, HI_sub_pp_dM_chi2_raw_acoup, HI_sub_pp_dM_chi2_raw_acodown, HI_sub_pp_dM_chi2_raw_nominal_no_bk,
             HI_sub_pp_dM_chi2_raw_nominal_mass_range, HI_sub_pp_dM_chi2_raw_HF_up, HI_sub_pp_dM_chi2_raw_HF_down, HI_sub_pp_dM_chi2_raw_1D_pT, 1, 0);

    // dW, FA, HI
    TGraphErrors *HI_pp_dWidth_chi2_raw_nominal = mergeGraphs(HI_dWidth_chi2_raw_nominal, pp_dWidth_chi2_raw_nominal);
    TGraphErrors *HI_pp_dWidth_chi2_raw_tnpU = mergeGraphs(HI_dWidth_chi2_raw_tnpU, pp_dWidth_chi2_raw_tnpU);
    TGraphErrors *HI_pp_dWidth_chi2_raw_tnpD = mergeGraphs(HI_dWidth_chi2_raw_tnpD, pp_dWidth_chi2_raw_tnpD);
    TGraphErrors *HI_pp_dWidth_chi2_raw_acoup = mergeGraphs(HI_dWidth_chi2_raw_acoup, pp_dWidth_chi2_raw_acoup);
    TGraphErrors *HI_pp_dWidth_chi2_raw_acodown = mergeGraphs(HI_dWidth_chi2_raw_acodown, pp_dWidth_chi2_raw_acodown);
    TGraphErrors *HI_pp_dWidth_chi2_raw_nominal_no_bk = mergeGraphs(HI_dWidth_chi2_raw_nominal_no_bk, pp_dWidth_chi2_raw_nominal_no_bk);
    TGraphErrors *HI_pp_dWidth_chi2_raw_nominal_mass_range = mergeGraphs(HI_dWidth_chi2_raw_nominal_mass_range, pp_dWidth_chi2_raw_nominal_mass_range);
    TGraphErrors *HI_pp_dWidth_chi2_raw_HF_up = mergeGraphs(HI_dWidth_chi2_raw_HF_up, pp_dWidth_chi2_raw_nominal);
    TGraphErrors *HI_pp_dWidth_chi2_raw_HF_down = mergeGraphs(HI_dWidth_chi2_raw_HF_down, pp_dWidth_chi2_raw_nominal);
    TGraphErrors *HI_pp_dWidth_chi2_raw_1D_pT = mergeGraphs(HI_dWidth_chi2_raw_nominal, pp_dWidth_chi2_raw_nominal_1D_pT);

    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal = getdiffplot(HI_pp_dWidth_chi2_raw_nominal);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_tnpU = getdiffplot(HI_pp_dWidth_chi2_raw_tnpU);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_tnpD = getdiffplot(HI_pp_dWidth_chi2_raw_tnpD);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_acoup = getdiffplot(HI_pp_dWidth_chi2_raw_acoup);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_acodown = getdiffplot(HI_pp_dWidth_chi2_raw_acodown);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal_no_bk = getdiffplot(HI_pp_dWidth_chi2_raw_nominal_no_bk);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal_mass_range = getdiffplot(HI_pp_dWidth_chi2_raw_nominal_mass_range);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_HF_up = getdiffplot(HI_pp_dWidth_chi2_raw_HF_up);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_HF_down = getdiffplot(HI_pp_dWidth_chi2_raw_HF_down);
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_1D_pT = getdiffplot(HI_pp_dWidth_chi2_raw_1D_pT);

    cosmetic(HI_pp_dWidth_chi2_raw_nominal, HI_pp_dWidth_chi2_raw_tnpU, HI_pp_dWidth_chi2_raw_tnpD, HI_pp_dWidth_chi2_raw_acoup, HI_pp_dWidth_chi2_raw_acodown, HI_pp_dWidth_chi2_raw_nominal_no_bk,
             HI_pp_dWidth_chi2_raw_nominal_mass_range, HI_pp_dWidth_chi2_raw_HF_up, HI_pp_dWidth_chi2_raw_HF_down, HI_pp_dWidth_chi2_raw_1D_pT, 0);
    draw(c_FA_dW, HI_pp_dWidth_chi2_raw_nominal, HI_pp_dWidth_chi2_raw_tnpU, HI_pp_dWidth_chi2_raw_tnpD, HI_pp_dWidth_chi2_raw_acoup, HI_pp_dWidth_chi2_raw_acodown, HI_pp_dWidth_chi2_raw_nominal_no_bk,
         HI_pp_dWidth_chi2_raw_nominal_mass_range, HI_pp_dWidth_chi2_raw_HF_up, HI_pp_dWidth_chi2_raw_HF_down, HI_pp_dWidth_chi2_raw_1D_pT, 0, 0);

    cosmetic(HI_sub_pp_dWidth_chi2_raw_nominal, HI_sub_pp_dWidth_chi2_raw_tnpU, HI_sub_pp_dWidth_chi2_raw_tnpD, HI_sub_pp_dWidth_chi2_raw_acoup, HI_sub_pp_dWidth_chi2_raw_acodown, HI_sub_pp_dWidth_chi2_raw_nominal_no_bk,
             HI_sub_pp_dWidth_chi2_raw_nominal_mass_range, HI_sub_pp_dWidth_chi2_raw_HF_up, HI_sub_pp_dWidth_chi2_raw_HF_down, HI_sub_pp_dWidth_chi2_raw_1D_pT, 0, 1);
    drawdiff(c_FA_dW_diff, HI_sub_pp_dWidth_chi2_raw_nominal, HI_sub_pp_dWidth_chi2_raw_tnpU, HI_sub_pp_dWidth_chi2_raw_tnpD, HI_sub_pp_dWidth_chi2_raw_acoup, HI_sub_pp_dWidth_chi2_raw_acodown, HI_sub_pp_dWidth_chi2_raw_nominal_no_bk,
             HI_sub_pp_dWidth_chi2_raw_nominal_mass_range, HI_sub_pp_dWidth_chi2_raw_HF_up, HI_sub_pp_dWidth_chi2_raw_HF_down, HI_sub_pp_dWidth_chi2_raw_1D_pT, 0, 0);

    // dM, FA, pp

    cosmeticpp(pp_dM_chi2_raw_nominal, pp_dM_chi2_raw_tnpU, pp_dM_chi2_raw_tnpD, pp_dM_chi2_raw_acoup, pp_dM_chi2_raw_acodown, pp_dM_chi2_raw_nominal_no_bk, pp_dM_chi2_raw_nominal_mass_range, pp_dM_chi2_raw_nominal_1D_pT, 1);

    draw(c_pp_FA_dM, pp_dM_chi2_raw_nominal, pp_dM_chi2_raw_tnpU, pp_dM_chi2_raw_tnpD, pp_dM_chi2_raw_acoup, pp_dM_chi2_raw_acodown, pp_dM_chi2_raw_nominal_no_bk, pp_dM_chi2_raw_nominal_mass_range, nullptr, nullptr, pp_dM_chi2_raw_nominal_1D_pT, 1, 0);

    // dW, FA, pp

    cosmeticpp(pp_dWidth_chi2_raw_nominal, pp_dWidth_chi2_raw_tnpU, pp_dWidth_chi2_raw_tnpD, pp_dWidth_chi2_raw_acoup, pp_dWidth_chi2_raw_acodown, pp_dWidth_chi2_raw_nominal_no_bk, pp_dWidth_chi2_raw_nominal_mass_range, pp_dWidth_chi2_raw_nominal_1D_pT, 0);

    draw(c_pp_FA_dW, pp_dWidth_chi2_raw_nominal, pp_dWidth_chi2_raw_tnpU, pp_dWidth_chi2_raw_tnpD, pp_dWidth_chi2_raw_acoup, pp_dWidth_chi2_raw_acodown, pp_dWidth_chi2_raw_nominal_no_bk, pp_dWidth_chi2_raw_nominal_mass_range, nullptr, nullptr, pp_dWidth_chi2_raw_nominal_1D_pT, 0, 0);

    io_helpers::ensureParentDir(PP_FINAL_DIR + "systematic/_");
    c_FA_dM->SaveAs(PP_FINAL_DIR + "systematic/FA_dM.png");
    c_FA_dM_diff->SaveAs(PP_FINAL_DIR + "systematic/FA_dM_diff.png");
    c_FA_dW->SaveAs(PP_FINAL_DIR + "systematic/FA_dW.png");
    c_FA_dW_diff->SaveAs(PP_FINAL_DIR + "systematic/FA_dW_diff.png");

    c_pp_FA_dM->SaveAs(PP_FINAL_DIR + "systematic/pp_FA_dM.png");
    c_pp_FA_dW->SaveAs(PP_FINAL_DIR + "systematic/pp_FA_dW.png");

    io_helpers::ensureParentDir(PP_FINAL_DIR + "nominal_syst_tgraph.root");
    TFile *nominal_syst = new TFile(PP_FINAL_DIR + "nominal_syst_tgraph.root", "RECREATE");
    nominal_syst->cd();

    HI_sub_pp_dM_chi2_raw_nominal->Write("HI_sub_pp_dM_chi2_raw_nominal", 2);
    HI_sub_pp_dM_chi2_raw_tnpU->Write("HI_sub_pp_dM_chi2_raw_tnpU", 2);
    HI_sub_pp_dM_chi2_raw_tnpD->Write("HI_sub_pp_dM_chi2_raw_tnpD", 2);
    HI_sub_pp_dM_chi2_raw_acoup->Write("HI_sub_pp_dM_chi2_raw_acoup", 2);
    HI_sub_pp_dM_chi2_raw_acodown->Write("HI_sub_pp_dM_chi2_raw_acodown", 2);
    HI_sub_pp_dM_chi2_raw_nominal_no_bk->Write("HI_sub_pp_dM_chi2_raw_nominal_no_bk", 2);
    HI_sub_pp_dM_chi2_raw_nominal_mass_range->Write("HI_sub_pp_dM_chi2_raw_nominal_mass_range", 2);
    HI_sub_pp_dM_chi2_raw_HF_up->Write("HI_sub_pp_dM_chi2_raw_HF_up", 2);
    HI_sub_pp_dM_chi2_raw_HF_down->Write("HI_sub_pp_dM_chi2_raw_HF_down", 2);
    HI_sub_pp_dM_chi2_raw_1D_pT->Write("HI_sub_pp_dM_chi2_raw_1D_pT", 2);

    HI_pp_dM_chi2_raw_nominal->Write("HI_pp_dM_chi2_raw_nominal", 2);
    HI_pp_dM_chi2_raw_tnpU->Write("HI_pp_dM_chi2_raw_tnpU", 2);
    HI_pp_dM_chi2_raw_tnpD->Write("HI_pp_dM_chi2_raw_tnpD", 2);
    HI_pp_dM_chi2_raw_acoup->Write("HI_pp_dM_chi2_raw_acoup", 2);
    HI_pp_dM_chi2_raw_acodown->Write("HI_pp_dM_chi2_raw_acodown", 2);
    HI_pp_dM_chi2_raw_nominal_no_bk->Write("HI_pp_dM_chi2_raw_nominal_no_bk", 2);
    HI_pp_dM_chi2_raw_nominal_mass_range->Write("HI_pp_dM_chi2_raw_nominal_mass_range", 2);
    HI_pp_dM_chi2_raw_HF_up->Write("HI_pp_dM_chi2_raw_HF_up", 2);
    HI_pp_dM_chi2_raw_HF_down->Write("HI_pp_dM_chi2_raw_HF_down", 2);
    HI_pp_dM_chi2_raw_1D_pT->Write("HI_pp_dM_chi2_raw_1D_pT", 2);

    HI_sub_pp_dWidth_chi2_raw_nominal->Write("HI_sub_pp_dWidth_chi2_raw_nominal", 2);
    HI_sub_pp_dWidth_chi2_raw_tnpU->Write("HI_sub_pp_dWidth_chi2_raw_tnpU", 2);
    HI_sub_pp_dWidth_chi2_raw_tnpD->Write("HI_sub_pp_dWidth_chi2_raw_tnpD", 2);
    HI_sub_pp_dWidth_chi2_raw_acoup->Write("HI_sub_pp_dWidth_chi2_raw_acoup", 2);
    HI_sub_pp_dWidth_chi2_raw_acodown->Write("HI_sub_pp_dWidth_chi2_raw_acodown", 2);
    HI_sub_pp_dWidth_chi2_raw_nominal_no_bk->Write("HI_sub_pp_dWidth_chi2_raw_nominal_no_bk", 2);
    HI_sub_pp_dWidth_chi2_raw_nominal_mass_range->Write("HI_sub_pp_dWidth_chi2_raw_nominal_mass_range", 2);
    HI_sub_pp_dWidth_chi2_raw_HF_up->Write("HI_sub_pp_dWidth_chi2_raw_HF_up", 2);
    HI_sub_pp_dWidth_chi2_raw_HF_down->Write("HI_sub_pp_dWidth_chi2_raw_HF_down", 2);
    HI_sub_pp_dWidth_chi2_raw_1D_pT->Write("HI_sub_pp_dWidth_chi2_raw_1D_pT", 2);

    HI_pp_dWidth_chi2_raw_nominal->Write("HI_pp_dWidth_chi2_raw_nominal", 2);
    HI_pp_dWidth_chi2_raw_tnpU->Write("HI_pp_dWidth_chi2_raw_tnpU", 2);
    HI_pp_dWidth_chi2_raw_tnpD->Write("HI_pp_dWidth_chi2_raw_tnpD", 2);
    HI_pp_dWidth_chi2_raw_acoup->Write("HI_pp_dWidth_chi2_raw_acoup", 2);
    HI_pp_dWidth_chi2_raw_acodown->Write("HI_pp_dWidth_chi2_raw_acodown", 2);
    HI_pp_dWidth_chi2_raw_nominal_no_bk->Write("HI_pp_dWidth_chi2_raw_nominal_no_bk", 2);
    HI_pp_dWidth_chi2_raw_nominal_mass_range->Write("HI_pp_dWidth_chi2_raw_nominal_mass_range", 2);
    HI_pp_dWidth_chi2_raw_HF_up->Write("HI_pp_dWidth_chi2_raw_HF_up", 2);
    HI_pp_dWidth_chi2_raw_HF_down->Write("HI_pp_dWidth_chi2_raw_HF_down", 2);
    HI_pp_dWidth_chi2_raw_1D_pT->Write("HI_pp_dWidth_chi2_raw_1D_pT", 2);
}
// =============================================================================
// get_systematic_stack body (was ~/pp_18/get_systematic_stack.C)
// =============================================================================

TH1D *convertGraphToHist(TGraphErrors *graph, const char *histName)
{
    int nPoints = graph->GetN();
    if (nPoints == 0)
    {
        std::cerr << "Error: Graph " << histName << " has no points!" << std::endl;
        return nullptr;
    }

    // Extract bin edges (assuming uniform bin width)
    double x, y;

    // Create histogram with the same binning as the graph
    TH1D *hist = new TH1D(histName, histName, nPoints, 0, 5);

    for (int i = 0; i < nPoints; i++)
    {
        graph->GetPoint(i, x, y);
        double errY = graph->GetErrorY(i);

        int bin = i + 1;
        hist->SetBinContent(bin, y);
        hist->SetBinError(bin, errY);
    }

    return hist;
}

void plotSystematicUncertainty(TCanvas *c1, TGraphErrors *nominal, TGraphErrors *tnpU, TGraphErrors *tnpD,
                               TGraphErrors *acoup, TGraphErrors *acodown, TGraphErrors *no_bk,
                               TGraphErrors *mass_range, TGraphErrors *HFup, TGraphErrors *HFdown, TGraphErrors *h_1D_pT, bool isdM, bool iseta)
{
    // Convert all TGraphErrors to TH1D
    TH1D *h_nominal = convertGraphToHist(nominal, "h_nominal");
    TH1D *h_tnpU = convertGraphToHist(tnpU, "h_tnpU");
    TH1D *h_tnpD = convertGraphToHist(tnpD, "h_tnpD");
    TH1D *h_acoup = convertGraphToHist(acoup, "h_acoup");
    TH1D *h_acodown = convertGraphToHist(acodown, "h_acodown");
    TH1D *h_no_bk = convertGraphToHist(no_bk, "h_no_bk");
    TH1D *h_mass_range = convertGraphToHist(mass_range, "h_mass_range");
    TH1D *h_mass_HFup = convertGraphToHist(HFup, "h_mass_HFup");
    TH1D *h_mass_HFdown = convertGraphToHist(HFdown, "h_mass_HFdown");
    TH1D *h_mass_1D_pT = convertGraphToHist(h_1D_pT, "h_1D_pT");

    h_nominal->SetDirectory(0);
    h_tnpU->SetDirectory(0);
    h_tnpD->SetDirectory(0);
    h_acoup->SetDirectory(0);
    h_acodown->SetDirectory(0);
    h_no_bk->SetDirectory(0);
    h_mass_range->SetDirectory(0);
    h_mass_HFup->SetDirectory(0);
    h_mass_HFdown->SetDirectory(0);
    h_mass_1D_pT->SetDirectory(0);

    // Create a histogram for total systematic uncertainty
    TH1D *h_nominalStat = (TH1D *)h_nominal->Clone("h_nominalStat");
    TH1D *h_totalSyst = (TH1D *)h_nominal->Clone("h_totalSyst");
    TH1D *h_tnpUSyst = (TH1D *)h_tnpU->Clone("h_tnpUSyst");
    TH1D *h_tnpDSyst = (TH1D *)h_tnpD->Clone("h_tnpDSyst");
    TH1D *h_acoupSyst = (TH1D *)h_acoup->Clone("h_acoupSyst");
    TH1D *h_acodownSyst = (TH1D *)h_acodown->Clone("h_acodownSyst");
    TH1D *h_no_bkSyst = (TH1D *)h_no_bk->Clone("h_no_bkSyst");
    TH1D *h_mass_rangeSyst = (TH1D *)h_mass_range->Clone("h_mass_rangeSyst");
    TH1D *h_mass_HFSyst = (TH1D *)h_mass_HFup->Clone("h_mass_HFupSyst");
    TH1D *h_mass_1DSyst = (TH1D *)h_mass_1D_pT->Clone("h_mass_1DSyst");

    h_nominalStat->Reset();
    h_totalSyst->Reset(); // Clear bin contents
    h_tnpUSyst->Reset();
    h_tnpDSyst->Reset();
    h_acoupSyst->Reset();
    h_acodownSyst->Reset();
    h_no_bkSyst->Reset();
    h_mass_rangeSyst->Reset();
    h_mass_HFSyst->Reset();
    h_mass_1DSyst->Reset();

    // Compute total systematic uncertainty bin by bin using quadrature sum
    for (int i = 1; i <= h_nominal->GetNbinsX(); i++)
    {
        double nominalerror = h_nominal->GetBinError(i);
        double nominalvalue = h_nominal->GetBinContent(i);
        double tnpUvalue = abs(nominalvalue - h_tnpU->GetBinContent(i));
        double tnpDvalue = abs(nominalvalue - h_tnpD->GetBinContent(i));
        double acoupvalue = abs(nominalvalue - h_acoup->GetBinContent(i));
        double acodownvalue = abs(nominalvalue - h_acodown->GetBinContent(i));
        double no_bkvalue = abs(nominalvalue - h_no_bk->GetBinContent(i));
        double mass_rangevalue = abs(nominalvalue - h_mass_range->GetBinContent(i));
        cout << "nominal is " << nominalvalue << "mass range point is " << h_mass_range->GetBinContent(i) << endl;
        cout << "mass_rangevalue " << mass_rangevalue << endl;
        double HF_upvalue = abs(nominalvalue - h_mass_HFup->GetBinContent(i));
        double HF_downvalue = abs(nominalvalue - h_mass_HFdown->GetBinContent(i));
        double pp_1D_pT_value = abs(nominalvalue - h_mass_1D_pT->GetBinContent(i));

        double FinalHF;
        double FinalTnP;
        double FinalAco;

        if (tnpUvalue > tnpDvalue)
        {
            FinalTnP = tnpUvalue;
        }
        else
        {
            FinalTnP = tnpDvalue;
        }

        if (acoupvalue > acodownvalue)
        {
            FinalAco = acoupvalue;
        }
        else
        {
            FinalAco = acodownvalue;
        }

        if (HF_upvalue > HF_downvalue)
        {
            FinalHF = HF_upvalue;
        }
        else
        {
            FinalHF = HF_downvalue;
        }

        double totalSyst = FinalTnP * FinalTnP + FinalAco * FinalAco + no_bkvalue * no_bkvalue + mass_rangevalue * mass_rangevalue + FinalHF * FinalHF;
        totalSyst = sqrt(totalSyst);

        h_nominalStat->SetBinContent(i, nominalerror / sqrt(2.30));
        h_totalSyst->SetBinContent(i, totalSyst);
        cout << "total syst is " << totalSyst << endl;
        h_tnpUSyst->SetBinContent(i, tnpUvalue);
        h_tnpDSyst->SetBinContent(i, tnpDvalue);
        h_acoupSyst->SetBinContent(i, acoupvalue);
        h_acodownSyst->SetBinContent(i, acodownvalue);
        h_no_bkSyst->SetBinContent(i, no_bkvalue);
        h_mass_rangeSyst->SetBinContent(i, mass_rangevalue);
        h_mass_HFSyst->SetBinContent(i, FinalHF);
        h_mass_1DSyst->SetBinContent(i, pp_1D_pT_value);

        // --- Table 3 dump (values in MeV; 1=0-100%, 2=0-10%, 3=10-20%, 4=20-30%, 5=30-100%)
        const char *obs = isdM ? "dM" : "dWidth";
        cout << "[syst " << obs << "] bin " << i << " : "
             << "stat="        << 1e3 * nominalerror / sqrt(2.30) << "  "
             << "MassRange="   << 1e3 * mass_rangevalue      << "  "
             << "BkgTemplate=" << 1e3 * no_bkvalue           << "  "
             << "Acoplanarity="<< 1e3 * FinalAco             << "  "
             << "Centrality="  << 1e3 * FinalHF              << "  "
             << "KinReweigh="  << 1e3 * pp_1D_pT_value       << "  "
             << "EffVar="      << 1e3 * FinalTnP             << "  "
             << "TOTAL="       << 1e3 * totalSyst            << " (MeV)" << endl;
    }

    c1->cd();

    // Plot nominal as a histogram
    /*h_nominal->SetLineColor(kBlack);
    h_nominal->SetLineWidth(2);
    h_nominal->Draw("HIST");*/

    // Plot variations as lines
    // Plot total systematic uncertainty
    h_nominalStat->SetLineColor(kBlack); // Gray shaded region
    h_nominalStat->SetLineWidth(2);

    h_totalSyst->SetLineColor(kTeal); // Gray shaded region
    h_totalSyst->SetLineWidth(2);
    h_totalSyst->SetTitle("");
    if (isdM)
        h_totalSyst->GetYaxis()->SetTitle("M_{HI} - M_{pp} Uncertainty (GeV)");
    if (!isdM)
        h_totalSyst->GetYaxis()->SetTitle("#Gamma_{HI} - #Gamma_{pp} Uncertainty (GeV)");

    h_totalSyst->GetXaxis()->SetTitle("Centrality");
    h_totalSyst->GetXaxis()->SetLabelSize(0);

    h_totalSyst->GetXaxis()->SetNdivisions(5, 0, 0, kFALSE);
    h_totalSyst->GetXaxis()->ChangeLabel(1, 0, 0.04, 11, -1, -1, "  0-100%");
    h_totalSyst->GetXaxis()->ChangeLabel(2, 0, 0.04, 11, -1, -1, "   0-10%");
    h_totalSyst->GetXaxis()->ChangeLabel(3, 0, 0.04, 11, -1, -1, "  10-20%");
    h_totalSyst->GetXaxis()->ChangeLabel(4, 0, 0.04, 11, -1, -1, "  20-30%");
    h_totalSyst->GetXaxis()->ChangeLabel(5, 0, 0.04, 11, -1, -1, " 30-100%");
    h_totalSyst->GetXaxis()->SetLabelOffset(0.03);
    if (iseta)
    {
        if (isdM)
        {
            h_totalSyst->GetYaxis()->SetRangeUser(0, 0.2);
        }
        else
        {
            h_totalSyst->GetYaxis()->SetRangeUser(0, 0.2);
        }
    }
    if (!iseta)
    {
        if (isdM)
        {
            h_totalSyst->GetYaxis()->SetRangeUser(0, 0.08);
        }
        else
        {
            h_totalSyst->GetYaxis()->SetRangeUser(0, 0.13);
        }
    }
    h_totalSyst->Draw("L");
    h_nominalStat->Draw("L SAME");

    h_tnpUSyst->SetLineWidth(2);
    h_tnpUSyst->SetLineColor(kRed);
    h_tnpUSyst->SetMarkerColor(kRed);

    h_tnpDSyst->SetLineWidth(2);
    h_tnpDSyst->SetLineColor(kBlue);
    h_tnpDSyst->SetMarkerColor(kBlue);

    h_acoupSyst->SetLineWidth(2);
    h_acoupSyst->SetLineColor(kGreen + 2);
    h_acoupSyst->SetMarkerColor(kGreen + 2);

    h_acodownSyst->SetLineWidth(2);
    h_acodownSyst->SetLineColor(kYellow + 2);
    h_acodownSyst->SetMarkerColor(kYellow + 2);

    h_no_bkSyst->SetLineWidth(2);
    h_no_bkSyst->SetLineColor(kMagenta);
    h_no_bkSyst->SetMarkerColor(kMagenta);

    h_mass_rangeSyst->SetLineWidth(2);
    h_mass_rangeSyst->SetLineColor(kOrange + 7);
    h_mass_rangeSyst->SetMarkerColor(kOrange + 7);

    h_mass_HFSyst->SetLineWidth(2);
    h_mass_HFSyst->SetLineColor(kGray + 2);
    h_mass_HFSyst->SetMarkerColor(kGray + 2);

    h_mass_1DSyst->SetLineWidth(2);
    h_mass_1DSyst->SetLineColor(kBrownCyan);
    h_mass_1DSyst->SetMarkerColor(kBrownCyan);

    h_tnpUSyst->Draw("L SAME");
    h_tnpDSyst->Draw("L SAME");
    h_acoupSyst->Draw("L SAME");
    h_acodownSyst->Draw("L SAME");
    h_no_bkSyst->Draw("L SAME");
    h_mass_rangeSyst->Draw("L SAME");
    h_mass_HFSyst->Draw("L SAME");
    h_mass_1DSyst->Draw("L SAME");

    // Add legend
    TLegend *legend = new TLegend(0.6, 0.6, 0.88, 0.88);
    // legend->AddEntry(h_nominal, "Nominal", "L");
    legend->AddEntry(h_nominalStat, "Nominal stat. uncertainty", "L");
    legend->AddEntry(h_totalSyst, "Total syst. uncertainty", "L");
    legend->AddEntry(h_tnpUSyst, "tnpU", "L");
    legend->AddEntry(h_tnpDSyst, "tnpD", "L");
    legend->AddEntry(h_acoupSyst, "acoup", "L");
    legend->AddEntry(h_acodownSyst, "acodown", "L");
    legend->AddEntry(h_no_bkSyst, "bk_off", "L");
    legend->AddEntry(h_mass_rangeSyst, "Mass range", "L");
    legend->AddEntry(h_mass_HFSyst, "HF", "L");
    legend->AddEntry(h_mass_1DSyst, "1D_pT", "L");
    legend->SetTextSize(0.03);              // Set text size
    legend->SetTextFont(42);                // Use a modern, clean font
    legend->SetBorderSize(0);               // Set border size (0 for no border)
    legend->SetLineColor(kBlack);           // Border color (if any)
    legend->SetLineWidth(0);                // Border line width
    legend->SetFillColorAlpha(kWhite, 0.1); // Background color with transparency
    legend->Draw("SAME");

    TPaveText *pave = new TPaveText(0.25, 0.75, 0.35, 0.85, "NDC"); // Normalized coordinates
    pave->SetFillColor(0);                                          // Transparent background
    pave->SetBorderSize(0);                                         // No border
    pave->SetTextSize(0.04);                                        // Adjust text size
    pave->SetTextFont(42);                                          // CMS-like font
    if (iseta)
        pave->AddText("|#eta| < 1");
    if (!iseta)
        pave->AddText("|#eta| < 2.4");
    pave->Draw("same");

    // Update canvas
    gPad->RedrawAxis();
}

void get_systematic_stack()
{
    setTDRStyle();

    TFile *f1 = io_helpers::openOrWarn(PP_FINAL_DIR + "nominal_syst_tgraph.root",
                                       "get_systematic_stack f1");
    if (!f1) {
        std::cerr << "[get_systematic_stack] FATAL: nominal_syst_tgraph.root missing; "
                     "run get_systematic first. Skipping stack." << std::endl;
        return;
    }

    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_nominal");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_tnpU = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_tnpU");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_tnpD = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_tnpD");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_acoup = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_acoup");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_acodown = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_acodown");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_nominal_no_bk");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_nominal_mass_range");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_HF_up = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_HF_up");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_HF_down = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_HF_down");
    TGraphErrors *HI_sub_pp_dM_chi2_raw_1D_pT = (TGraphErrors *)f1->Get("HI_sub_pp_dM_chi2_raw_1D_pT");

    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_nominal");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_tnpU = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_tnpU");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_tnpD = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_tnpD");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_acoup = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_acoup");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_acodown = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_acodown");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal_no_bk = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_nominal_no_bk");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_nominal_mass_range = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_nominal_mass_range");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_HF_up = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_HF_up");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_HF_down = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_HF_down");
    TGraphErrors *HI_sub_pp_dWidth_chi2_raw_1D_pT = (TGraphErrors *)f1->Get("HI_sub_pp_dWidth_chi2_raw_1D_pT");

    TCanvas *c_HI_sub_pp_dM_chi2_raw_stack = new TCanvas("c_HI_sub_pp_dM_chi2_raw_stack", "", 800, 800);
    TCanvas *c_HI_sub_pp_dWidth_chi2_raw_stack = new TCanvas("c_HI_sub_pp_dWidth_chi2_raw_stack", "", 800, 800);

    plotSystematicUncertainty(c_HI_sub_pp_dM_chi2_raw_stack, HI_sub_pp_dM_chi2_raw_nominal, HI_sub_pp_dM_chi2_raw_tnpU, HI_sub_pp_dM_chi2_raw_tnpD, HI_sub_pp_dM_chi2_raw_acoup, HI_sub_pp_dM_chi2_raw_acodown,
                              HI_sub_pp_dM_chi2_raw_nominal_no_bk, HI_sub_pp_dM_chi2_raw_nominal_mass_range, HI_sub_pp_dM_chi2_raw_HF_up, HI_sub_pp_dM_chi2_raw_HF_down,HI_sub_pp_dM_chi2_raw_1D_pT, 1, 0);
    CMS_lumi(c_HI_sub_pp_dM_chi2_raw_stack, 13, 10);

    plotSystematicUncertainty(c_HI_sub_pp_dWidth_chi2_raw_stack, HI_sub_pp_dWidth_chi2_raw_nominal, HI_sub_pp_dWidth_chi2_raw_tnpU, HI_sub_pp_dWidth_chi2_raw_tnpD, HI_sub_pp_dWidth_chi2_raw_acoup, HI_sub_pp_dWidth_chi2_raw_acodown,
                              HI_sub_pp_dWidth_chi2_raw_nominal_no_bk, HI_sub_pp_dWidth_chi2_raw_nominal_mass_range, HI_sub_pp_dWidth_chi2_raw_HF_up, HI_sub_pp_dWidth_chi2_raw_HF_down,HI_sub_pp_dWidth_chi2_raw_1D_pT, 0, 0);
    CMS_lumi(c_HI_sub_pp_dWidth_chi2_raw_stack, 13, 10);

    c_HI_sub_pp_dM_chi2_raw_stack->SaveAs(PP_FINAL_DIR + "systematic/FA_dM_diff_stack.png");
    c_HI_sub_pp_dWidth_chi2_raw_stack->SaveAs(PP_FINAL_DIR + "systematic/FA_dW_diff_stack.png");
}
// =============================================================================
// Driver: run both halves of stage 14 in one ACLiC build.
// =============================================================================
void systematics(int version = 2)
{
   get_systematic(version);
   get_systematic_stack();
}

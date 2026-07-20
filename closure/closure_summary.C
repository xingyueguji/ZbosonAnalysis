// =============================================================================
// closure_summary — STANDALONE CLOSURE STUDY (not part of the pipeline)
// =============================================================================
// Reads output/closure/closure_results.txt (written by closure_fits.C) and
// draws the closure best-fit points as two TGraphErrors panels sharing one
// category x-axis — all PbPb points then the pp point:
//
//   x: PbPb 0-10% | PbPb 10-20% | PbPb 20-30% | PbPb 30-100% |
//      PbPb 0-100% (self-fit) | pp MC v1
//   y (top):    best-fit mass shift  Delta-m     (MeV)
//   y (bottom): best-fit width smear Delta-Gamma (MeV)
//
// Error bars are the 1D 1-sigma from the dchi2 = 2.3 walk. Perfect closure
// is the dashed zero line.
//
// Output: output/closure/chi2/closure_summary.png
//         output/closure/chi2/closure_summary.root  (both TGraphErrors)
// Run:    cd closure && root -b -q -l 'closure_summary.C+'
// =============================================================================

#include "paths.h"

#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"
#include "TLine.h"
#include "TLatex.h"

#include <fstream>
#include <sstream>
#include <string>
#include <map>
#include <vector>
#include <iostream>
#include <cmath>

void closure_summary()
{
    gStyle->SetOptStat(0);

    // ---- parse closure_results.txt ----
    // line format: tag  shift +- err  smear +- err  chi2/bins  validity
    const TString results_path = CLOSURE_OUTPUT_DIR + "closure_results.txt";
    std::ifstream in(results_path.Data());
    if (!in)
    {
        std::cerr << "[closure_summary] cannot open " << results_path
                  << " — run closure_fits.C first\n";
        return;
    }

    struct Point
    {
        double shift = 0, shiftErr = 0, smear = 0, smearErr = 0;
        bool found = false;
    };
    std::map<std::string, Point> results;
    std::string line;
    while (std::getline(in, line))
    {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream iss(line);
        std::string tag, pm1, pm2, chi2str, validstr;
        Point p;
        if (iss >> tag >> p.shift >> pm1 >> p.shiftErr
                >> p.smear >> pm2 >> p.smearErr >> chi2str >> validstr)
        {
            p.found = true;
            results[tag] = p;
        }
    }
    in.close();

    // ---- point order on the x axis: all PbPb points, then pp ----
    const std::vector<std::pair<std::string, TString>> order = {
        {"pbpb_mc_cent_0_10",   "PbPb 0-10%"},
        {"pbpb_mc_cent_10_20",  "PbPb 10-20%"},
        {"pbpb_mc_cent_20_30",  "PbPb 20-30%"},
        {"pbpb_mc_cent_30_100", "PbPb 30-100%"},
        {"pbpb_mc_cent_0_100",  "PbPb 0-100% (self)"},
        {"ppmc_v1",             "pp MC v1"},
    };

    TGraphErrors *gShift = new TGraphErrors();
    TGraphErrors *gSmear = new TGraphErrors();
    gShift->SetName("g_closure_shift");
    gSmear->SetName("g_closure_smear");

    const int nCat = (int)order.size();
    TH1F *frameTop = new TH1F("frameTop", ";;best-fit #Deltam (MeV)",       nCat, 0, nCat);
    TH1F *frameBot = new TH1F("frameBot", ";;best-fit #Delta#Gamma (MeV)",  nCat, 0, nCat);

    double yMaxS = 0, yMaxW = 0;
    int np = 0;
    for (int i = 0; i < nCat; ++i)
    {
        auto it = results.find(order[i].first);
        frameTop->GetXaxis()->SetBinLabel(i + 1, order[i].second);
        frameBot->GetXaxis()->SetBinLabel(i + 1, order[i].second);
        if (it == results.end() || !it->second.found)
        {
            std::cerr << "[closure_summary] missing result for " << order[i].first << " — skipped\n";
            continue;
        }
        const Point &p = it->second;
        const double x = i + 0.5;
        gShift->SetPoint(np, x, p.shift);
        gShift->SetPointError(np, 0, p.shiftErr);
        gSmear->SetPoint(np, x, p.smear);
        gSmear->SetPointError(np, 0, p.smearErr);
        yMaxS = std::max(yMaxS, std::abs(p.shift) + p.shiftErr);
        yMaxW = std::max(yMaxW, std::abs(p.smear) + p.smearErr);
        ++np;
    }
    if (np == 0)
    {
        std::cerr << "[closure_summary] no points parsed — nothing to draw\n";
        return;
    }

    frameTop->GetYaxis()->SetRangeUser(-1.35 * yMaxS, 1.35 * yMaxS);
    frameBot->GetYaxis()->SetRangeUser(-1.35 * yMaxW, 1.35 * yMaxW);

    for (TGraphErrors *g : {gShift, gSmear})
    {
        g->SetMarkerStyle(20);
        g->SetMarkerSize(1.3);
        g->SetLineWidth(2);
    }
    gShift->SetMarkerColor(kBlue + 1);
    gShift->SetLineColor(kBlue + 1);
    gSmear->SetMarkerColor(kRed + 1);
    gSmear->SetLineColor(kRed + 1);

    // ---- draw: two pads sharing the category axis ----
    TCanvas *c = new TCanvas("c_closure_summary", "closure summary", 1000, 900);
    TPad *pTop = new TPad("pTop", "", 0, 0.50, 1, 1);
    TPad *pBot = new TPad("pBot", "", 0, 0,    1, 0.50);
    for (TPad *p : {pTop, pBot})
    {
        p->SetLeftMargin(0.12);
        p->SetRightMargin(0.04);
        p->SetTicks(1, 1);
        p->SetGridy(1);
    }
    pTop->SetBottomMargin(0.14);
    pBot->SetBottomMargin(0.16);
    pTop->Draw();
    pBot->Draw();

    auto style_frame = [](TH1F *f) {
        f->GetXaxis()->SetLabelSize(0.055);
        f->GetYaxis()->SetLabelSize(0.045);
        f->GetYaxis()->SetTitleSize(0.055);
        f->GetYaxis()->SetTitleOffset(0.9);
    };
    style_frame(frameTop);
    style_frame(frameBot);

    pTop->cd();
    frameTop->Draw("AXIS");
    TLine *z1 = new TLine(0, 0, nCat, 0);
    z1->SetLineStyle(2);
    z1->Draw();
    gShift->Draw("P SAME");
    TLatex tl;
    tl.SetNDC();
    tl.SetTextSize(0.045);
    tl.DrawLatex(0.14, 0.86, "Closure best fits, zero-centered 41#times41 grid (5 MeV steps)");
    tl.SetTextSize(0.038);
    tl.DrawLatex(0.14, 0.79, "errors: 1#sigma (1D) from #Delta#chi^{2} = 2.3 walk");

    pBot->cd();
    frameBot->Draw("AXIS");
    TLine *z2 = new TLine(0, 0, nCat, 0);
    z2->SetLineStyle(2);
    z2->Draw();
    gSmear->Draw("P SAME");

    const TString outDir = CLOSURE_OUTPUT_DIR + "chi2/";
    gSystem->mkdir(outDir, kTRUE);
    c->SaveAs(outDir + "closure_summary.png");

    TFile *fOut = TFile::Open(outDir + "closure_summary.root", "RECREATE");
    gShift->Write();
    gSmear->Write();
    fOut->Close();

    std::cout << "[closure_summary] wrote " << outDir << "closure_summary.{png,root}"
              << "  (" << np << " points)\n";
}

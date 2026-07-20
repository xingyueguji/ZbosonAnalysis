// =============================================================================
// closure_fits — STANDALONE CLOSURE STUDY (not part of the pipeline)
// =============================================================================
// Runs both closure χ² scans against the zero-centered inclusive PbPb
// template grid built by build_closure_template.C (41x41, ±0.100 GeV,
// exactly 5 MeV steps, (0,0) = grid point (20,20)):
//
//   Test 1 — PbPb template → pp MC v1 inclusive spectrum
//            (output/closure/pp_mc_v1.root : h_v1_nominal)
//   Test 2 — PbPb inclusive template → PbPb MC binned in centrality
//            (output/pbpb/rootfile/mc_signal.root : FA_nominal_0..3,
//             plus FA_nominal_4 as a self-fit sanity check)
//
// Fit machinery is based on the iso study's closure_test_PbPb_template.C
// (area-normalize + Rebin(4), per-bin χ² with combined errors), plus the
// Δχ² = 2.3 uncertainty walk from pp_chi2_scan.C and a target-vs-best-fit
// overlay with a ratio pad.
//
// Outputs (all under output/closure/chi2/):
//   chi2_<tag>.png / chi2_<tag>.root   2D χ² map + best-fit marker
//   overlay_<tag>.png                  target vs best-fit template + ratio
//   ../closure_results.txt             one summary line per target
//
// Run:  cd closure && root -b -q -l 'closure_fits.C+'
// =============================================================================

#include "../pp/paths.h"
#include "paths.h"

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"
#include "TMarker.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>

// ===========================================================================
// helpers — same as closure_test_PbPb_template.C
// ===========================================================================

static void areanormalize(TH1 *h)
{
    if (!h)
        return;
    double n = h->Integral("width");
    if (n > 0)
        h->Scale(1.0 / n);
}

static double bin_chi2(TH1D *h1, TH1D *h2)
{
    if (!h1 || !h2)
        return -1;
    int n1 = h1->GetNbinsX(), n2 = h2->GetNbinsX();
    if (n1 != n2)
    {
        std::cerr << "[chi2] bin mismatch " << n1 << " vs " << n2 << "\n";
        return -1;
    }
    double chi2 = 0;
    for (int i = 1; i <= n1; ++i)
    {
        double num = std::pow(h1->GetBinContent(i) - h2->GetBinContent(i), 2);
        double den = std::pow(h1->GetBinError(i), 2) + std::pow(h2->GetBinError(i), 2);
        if (den > 0)
            chi2 += num / den;
    }
    return chi2;
}

struct ScanResult
{
    TH2D *map = nullptr;
    TH1D *dataRebinned = nullptr;   // area-normalized + rebinned fit target
    TH1D *bestTemplate = nullptr;   // area-normalized + rebinned best-fit template
    int iShiftMin = -1, iSmearMin = -1;
    double shiftMin = 0, smearMin = 0;
    double chi2Min = 1e30;
    int ndf = 0;
};

static ScanResult runChi2(TH1D *h_data_in,
                          TFile *fTemplate,
                          const char *templateNameFmt,
                          const char *tag,
                          int nShift, int nSmear,
                          double shiftLo, double shiftHi,
                          double smearLo, double smearHi,
                          int rebin = 4)
{
    const int nbins_data = h_data_in->GetNbinsX();
    if (TH1D *h_t0 = (TH1D *)fTemplate->Get(Form(templateNameFmt, 0, 0)))
    {
        if (h_t0->GetNbinsX() != nbins_data)
        {
            std::cerr << "[runChi2:" << tag << "] BIN MISMATCH: template has "
                      << h_t0->GetNbinsX() << " bins, data has "
                      << nbins_data << " — aborting this target\n";
            return {};
        }
    }
    else
    {
        std::cerr << "[runChi2:" << tag << "] cannot read template[0][0] (\""
                  << Form(templateNameFmt, 0, 0) << "\") — aborting\n";
        return {};
    }

    const double hsLo = shiftLo - ((shiftHi - shiftLo) / (nShift - 1)) / 2.0;
    const double hsHi = shiftHi + ((shiftHi - shiftLo) / (nShift - 1)) / 2.0;
    const double hyLo = smearLo - ((smearHi - smearLo) / (nSmear - 1)) / 2.0;
    const double hyHi = smearHi + ((smearHi - smearLo) / (nSmear - 1)) / 2.0;

    TH2D *map = new TH2D(Form("chi2_%s", tag),
                         Form("%s; mass shift (GeV); smear (GeV)", tag),
                         nShift, hsLo, hsHi, nSmear, hyLo, hyHi);
    map->SetDirectory(nullptr);

    TH1D *h_data = (TH1D *)h_data_in->Clone(Form("h_data_%s", tag));
    h_data->SetDirectory(nullptr);
    areanormalize(h_data);
    h_data->Rebin(rebin);

    ScanResult r;
    r.map = map;
    r.dataRebinned = h_data;
    r.ndf = h_data->GetNbinsX();

    for (int is = 0; is < nShift; ++is)
    {
        for (int ks = 0; ks < nSmear; ++ks)
        {
            TH1D *h_mc_src = (TH1D *)fTemplate->Get(Form(templateNameFmt, is, ks));
            if (!h_mc_src)
                continue;
            TH1D *h_mc = (TH1D *)h_mc_src->Clone(Form("h_mc_%s_%d_%d", tag, is, ks));
            h_mc->SetDirectory(nullptr);
            areanormalize(h_mc);
            h_mc->Rebin(rebin);

            double c = bin_chi2(h_data, h_mc);
            map->SetBinContent(is + 1, ks + 1, c);
            if (c >= 0 && c < r.chi2Min)
            {
                r.chi2Min = c;
                r.iShiftMin = is;
                r.iSmearMin = ks;
                delete r.bestTemplate;
                r.bestTemplate = (TH1D *)h_mc->Clone(Form("best_mc_%s", tag));
                r.bestTemplate->SetDirectory(nullptr);
            }
            delete h_mc;
        }
    }

    if (r.iShiftMin < 0)   // every template read failed / every χ² invalid
    {
        std::cerr << "[runChi2:" << tag << "] no valid χ² point found — aborting\n";
        delete map;
        delete h_data;
        return {};
    }

    r.shiftMin = map->GetXaxis()->GetBinCenter(r.iShiftMin + 1);
    r.smearMin = map->GetYaxis()->GetBinCenter(r.iSmearMin + 1);
    return r;
}

// ===========================================================================
// Δχ² = 2.3 uncertainty walk — same as pp_chi2_scan.C::computeChi2Uncertainty
// ===========================================================================

struct ChiUnc
{
    double shift_minus = 0, shift_plus = 0;
    double smear_minus = 0, smear_plus = 0;
    double shift_err_LHS = 0, shift_err_RHS = 0;
    double smear_err_Bot = 0, smear_err_Top = 0;
    double shift_err_2D = 0, smear_err_2D = 0;
    double shift_err_1D = 0, smear_err_1D = 0;
    bool   valid = false;
};

static ChiUnc computeChi2Uncertainty(TH2D *map, int iShiftMin, int iSmearMin,
                                     double chi2Min, double dchi2 = 2.3)
{
    ChiUnc u;
    if (!map) return u;

    const int nX  = map->GetNbinsX();
    const int nY  = map->GetNbinsY();
    const int ibX = iShiftMin + 1;   // ROOT 1-based bin index
    const int ibY = iSmearMin + 1;
    const double thr     = chi2Min + dchi2;
    const double shiftAt = map->GetXaxis()->GetBinCenter(ibX);
    const double smearAt = map->GetYaxis()->GetBinCenter(ibY);

    auto interp = [&](double x_lo, double c_lo, double x_hi, double c_hi) {
        const double dc = c_hi - c_lo;
        if (std::abs(dc) < 1e-12) return 0.5 * (x_lo + x_hi);
        return x_lo + (thr - c_lo) * (x_hi - x_lo) / dc;
    };

    bool f_lhs = false, f_rhs = false, f_bot = false, f_top = false;
    double shift_minus = map->GetXaxis()->GetBinLowEdge(1);
    double shift_plus  = map->GetXaxis()->GetBinUpEdge(nX);
    double smear_minus = map->GetYaxis()->GetBinLowEdge(1);
    double smear_plus  = map->GetYaxis()->GetBinUpEdge(nY);

    for (int i = ibX; i >= 2; --i) {
        double c_in  = map->GetBinContent(i,     ibY);
        double c_out = map->GetBinContent(i - 1, ibY);
        if (c_in <= thr && c_out > thr) {
            shift_minus = interp(map->GetXaxis()->GetBinCenter(i - 1), c_out,
                                 map->GetXaxis()->GetBinCenter(i),     c_in);
            f_lhs = true;
            break;
        }
    }
    for (int i = ibX; i <= nX - 1; ++i) {
        double c_in  = map->GetBinContent(i,     ibY);
        double c_out = map->GetBinContent(i + 1, ibY);
        if (c_in <= thr && c_out > thr) {
            shift_plus = interp(map->GetXaxis()->GetBinCenter(i),     c_in,
                                map->GetXaxis()->GetBinCenter(i + 1), c_out);
            f_rhs = true;
            break;
        }
    }
    for (int j = ibY; j >= 2; --j) {
        double c_in  = map->GetBinContent(ibX, j);
        double c_out = map->GetBinContent(ibX, j - 1);
        if (c_in <= thr && c_out > thr) {
            smear_minus = interp(map->GetYaxis()->GetBinCenter(j - 1), c_out,
                                 map->GetYaxis()->GetBinCenter(j),     c_in);
            f_bot = true;
            break;
        }
    }
    for (int j = ibY; j <= nY - 1; ++j) {
        double c_in  = map->GetBinContent(ibX, j);
        double c_out = map->GetBinContent(ibX, j + 1);
        if (c_in <= thr && c_out > thr) {
            smear_plus = interp(map->GetYaxis()->GetBinCenter(j),     c_in,
                                map->GetYaxis()->GetBinCenter(j + 1), c_out);
            f_top = true;
            break;
        }
    }

    u.shift_minus   = shift_minus;
    u.shift_plus    = shift_plus;
    u.smear_minus   = smear_minus;
    u.smear_plus    = smear_plus;
    u.shift_err_LHS = shiftAt - shift_minus;
    u.shift_err_RHS = shift_plus - shiftAt;
    u.smear_err_Bot = smearAt - smear_minus;
    u.smear_err_Top = smear_plus - smearAt;
    u.shift_err_2D  = std::max(u.shift_err_LHS, u.shift_err_RHS);
    u.smear_err_2D  = std::max(u.smear_err_Bot, u.smear_err_Top);
    const double k = std::sqrt(dchi2);
    u.shift_err_1D = u.shift_err_2D / k;
    u.smear_err_1D = u.smear_err_2D / k;
    u.valid = f_lhs && f_rhs && f_bot && f_top;
    return u;
}

// ===========================================================================
// target-vs-best-fit overlay with ratio pad
// ===========================================================================

static void drawOverlay(const ScanResult &r, const TString &title,
                        const TString &outPng)
{
    TCanvas *c = new TCanvas(Form("c_ov_%s", outPng.Data()), "", 900, 900);
    TPad *pTop = new TPad("pTop", "", 0, 0.32, 1, 1);
    TPad *pBot = new TPad("pBot", "", 0, 0,    1, 0.32);
    pTop->SetBottomMargin(0.02);
    pBot->SetTopMargin(0.03);
    pBot->SetBottomMargin(0.30);
    pTop->Draw();
    pBot->Draw();

    pTop->cd();
    TH1D *hd = (TH1D *)r.dataRebinned->Clone();
    TH1D *hm = (TH1D *)r.bestTemplate->Clone();
    hd->SetDirectory(nullptr);
    hm->SetDirectory(nullptr);
    hd->SetTitle(title + ";;normalized entries / bin");
    hd->SetLineColor(kBlack);
    hd->SetMarkerColor(kBlack);
    hd->SetMarkerStyle(20);
    hd->GetXaxis()->SetLabelSize(0);
    hm->SetLineColor(kRed);
    hm->SetLineWidth(2);
    hd->Draw("E1");
    hm->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.62, 0.72, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(hd, "fit target", "pe");
    leg->AddEntry(hm, Form("best template (%.1f, %.1f) MeV",
                           1000 * r.shiftMin, 1000 * r.smearMin), "l");
    leg->Draw();

    TLatex tl;
    tl.SetNDC();
    tl.SetTextSize(0.035);
    tl.DrawLatex(0.15, 0.84, Form("#chi^{2}_{min}/bins = %.1f / %d", r.chi2Min, r.ndf));

    pBot->cd();
    TH1D *hr = (TH1D *)hd->Clone();
    hr->SetDirectory(nullptr);
    hr->Divide(hm);
    hr->SetTitle(";m_{#mu#mu} (GeV);target / template");
    hr->GetYaxis()->SetRangeUser(0.8, 1.2);
    hr->GetXaxis()->SetLabelSize(0.10);
    hr->GetXaxis()->SetTitleSize(0.12);
    hr->GetYaxis()->SetLabelSize(0.08);
    hr->GetYaxis()->SetTitleSize(0.10);
    hr->GetYaxis()->SetTitleOffset(0.5);
    hr->Draw("E1");
    TLine *l1 = new TLine(hr->GetXaxis()->GetXmin(), 1.0, hr->GetXaxis()->GetXmax(), 1.0);
    l1->SetLineStyle(2);
    l1->Draw();

    c->SaveAs(outPng);
    delete c;
}

// ===========================================================================
// driver
// ===========================================================================

void closure_fits()
{
    const TString outDir = CLOSURE_OUTPUT_DIR + "chi2/";
    gSystem->mkdir(outDir, kTRUE);
    gStyle->SetOptStat(0);
    TH1::SetDefaultSumw2();   // chi2 uses GetBinError → ensure clones/new hists track errors

    // ---- scan parameters: must match make_closure_ratio / build_closure_template ----
    const int nShift = 41;
    const int nSmear = 41;
    const double shiftLo = -0.100, shiftHi = 0.100;
    const double smearLo = -0.100, smearHi = 0.100;
    const int rebin = 4;

    const TString templatePath = CLOSURE_OUTPUT_DIR + "template_PbPb_closure.root";
    TFile *fTempl = TFile::Open(templatePath, "READ");
    if (!fTempl || fTempl->IsZombie())
    {
        std::cerr << "[closure_fits] cannot open template file:\n    " << templatePath
                  << "\n    run build_closure_template.C first.\n";
        return;
    }

    // ---- fit targets: {file, key, tag, human title} ----
    struct Target
    {
        TString file, key, tag, title;
    };
    const std::vector<Target> targets = {
        // Test 1: PbPb inclusive template → pp MC v1 inclusive spectrum
        {CLOSURE_OUTPUT_DIR + "pp_mc_v1.root", "h_v1_nominal",
         "ppmc_v1", "PbPb template #rightarrow pp MC v1 (closure)"},
        // Test 2: PbPb inclusive template → PbPb MC binned in centrality
        {PP_PBPB_OUTPUT_DIR + "mc_signal.root", "FA_nominal_0",
         "pbpb_mc_cent_0_10", "PbPb inclusive template #rightarrow PbPb MC 0-10%"},
        {PP_PBPB_OUTPUT_DIR + "mc_signal.root", "FA_nominal_1",
         "pbpb_mc_cent_10_20", "PbPb inclusive template #rightarrow PbPb MC 10-20%"},
        {PP_PBPB_OUTPUT_DIR + "mc_signal.root", "FA_nominal_2",
         "pbpb_mc_cent_20_30", "PbPb inclusive template #rightarrow PbPb MC 20-30%"},
        {PP_PBPB_OUTPUT_DIR + "mc_signal.root", "FA_nominal_3",
         "pbpb_mc_cent_30_100", "PbPb inclusive template #rightarrow PbPb MC 30-100%"},
        {PP_PBPB_OUTPUT_DIR + "mc_signal.root", "FA_nominal_4",
         "pbpb_mc_cent_0_100", "PbPb inclusive template #rightarrow PbPb MC 0-100% (self-fit sanity)"},
    };

    std::ofstream summary((CLOSURE_OUTPUT_DIR + "closure_results.txt").Data());
    summary << "# tag   shift[MeV] +-err1D   smear[MeV] +-err1D   chi2min/bins   (dchi2=2.3 walk; err valid?)\n";

    for (const auto &t : targets)
    {
        TFile *fT = TFile::Open(t.file, "READ");
        if (!fT || fT->IsZombie())
        {
            std::cerr << "[closure_fits] cannot open " << t.file << " — skipping " << t.tag << "\n";
            continue;
        }
        TH1D *h_data = (TH1D *)fT->Get(t.key);
        if (!h_data)
        {
            std::cerr << "[closure_fits] missing hist " << t.key << " in " << t.file
                      << " — skipping " << t.tag << "\n";
            fT->Close();
            continue;
        }

        std::cout << "\n=== Closure fit: " << t.tag << " ===\n";
        ScanResult r = runChi2(h_data, fTempl,
                               "template_FA_nominal_%d_%d_4",
                               t.tag.Data(),
                               nShift, nSmear,
                               shiftLo, shiftHi, smearLo, smearHi, rebin);
        if (!r.map)
        {
            fT->Close();
            continue;
        }

        ChiUnc u = computeChi2Uncertainty(r.map, r.iShiftMin, r.iSmearMin, r.chi2Min);

        std::cout << "  best fit: chi2_min = " << r.chi2Min << " / " << r.ndf << " bins"
                  << "   shift = " << 1000 * r.shiftMin << " MeV"
                  << "   smear = " << 1000 * r.smearMin << " MeV"
                  << "   (idx " << r.iShiftMin << ", " << r.iSmearMin << ")\n";
        std::cout << "  dchi2=2.3: shift +- " << 1000 * u.shift_err_1D
                  << " MeV (1D), smear +- " << 1000 * u.smear_err_1D
                  << " MeV (1D), contour-closed = " << (u.valid ? "yes" : "NO") << "\n";

        summary << t.tag << "   "
                << 1000 * r.shiftMin << " +- " << 1000 * u.shift_err_1D << "   "
                << 1000 * r.smearMin << " +- " << 1000 * u.smear_err_1D << "   "
                << r.chi2Min << "/" << r.ndf << "   "
                << (u.valid ? "valid" : "OPEN-CONTOUR") << "\n";

        // ---- save the 2D chi2 map ----
        TCanvas *c = new TCanvas(Form("c_chi2_%s", t.tag.Data()), t.tag, 1000, 1000);
        c->SetTicks(1, 1);
        c->SetFrameLineWidth(2);
        c->SetRightMargin(0.14);
        gStyle->SetPalette(kRainBow);
        r.map->SetTitle(t.title + "; mass shift (GeV); smear (GeV)");
        r.map->Draw("COLZ");
        TMarker *mk = new TMarker(r.shiftMin, r.smearMin, 29);
        mk->SetMarkerColor(kBlack);
        mk->SetMarkerSize(2.0);
        mk->Draw("SAME");
        TLatex tl;
        tl.SetNDC();
        tl.SetTextSize(0.028);
        tl.DrawLatex(0.14, 0.93, Form("min (%.1f, %.1f) MeV   #chi^{2} = %.1f",
                                      1000 * r.shiftMin, 1000 * r.smearMin, r.chi2Min));
        c->SaveAs(outDir + "chi2_" + t.tag + ".png");

        TFile *fOut = TFile::Open(outDir + "chi2_" + t.tag + ".root", "RECREATE");
        r.map->Write(Form("chi2_%s", t.tag.Data()));
        fOut->Close();
        delete c;

        // ---- target-vs-best-fit overlay ----
        drawOverlay(r, t.title, outDir + "overlay_" + t.tag + ".png");

        fT->Close();
    }

    summary.close();
    fTempl->Close();
    std::cout << "\n[closure_fits] done — outputs in " << outDir << "\n"
              << "  summary: " << CLOSURE_OUTPUT_DIR << "closure_results.txt\n";
}

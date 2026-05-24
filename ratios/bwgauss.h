// =============================================================================
// bwgauss
// =============================================================================
// Renamed from ~/bwgaus/pesudoex.h. Class renamed pesudoex -> bwgauss.
//
// Currently implements a Breit-Wigner / Breit-Wigner ratio: two RooBreitWigner
// PDFs (nominal and shifted) sharing one observable, with a method to compute
// the formula ratio @0/@1. The Gauss-related members (Gausmean, bwGaus,
// GausGaus, BWGaus, dofftconvolution) are dormant in the current pipeline —
// they exist for the historical BW⊗Gauss path that the analysis ran earlier
// but no longer uses. See ratios/README.md for prune-candidate notes.
//
// Changes vs. the original:
//   - Class renamed pesudoex -> bwgauss
//   - Dropped the large /* ... */ blocks inside plotPdf and plotpedplot;
//     those drew an annotated comparison canvas and have been disabled for
//     a long time. The active code paths (file writes) are unchanged.
//   - Everything else preserved verbatim so behavior matches the old script.
// =============================================================================
#pragma once

#include <RooPlot.h>
#include <RooAbsPdf.h>
#include <RooRealVar.h>
#include <RooBreitWigner.h>
#include <RooGaussian.h>
#include <RooFFTConvPdf.h>
#include <RooFormulaVar.h>
#include <RooArgList.h>
#include <RooBinning.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TFile.h>
#include <TF1.h>
#include <TNamed.h>
#include <TString.h>
#include <iostream>
#include <cmath>

class bwgauss
{
public:
    bwgauss();
    bwgauss(double bwmean, double bwwidth, double secondbwmean, double secondbwwidth);

    RooFFTConvPdf *dofftconvolution(RooAbsPdf *pdf1, RooAbsPdf *pdf2, RooRealVar *x);
    RooFormulaVar *CreateRatio(const RooAbsPdf *pdf1, const RooAbsPdf *pdf2, RooRealVar *x);
    double findMaxValue(RooAbsPdf *pdf, RooRealVar *x);
    double findFWHM(RooAbsPdf *pdf, RooRealVar *x);
    void plotPdf(RooAbsPdf *pdf, RooAbsPdf *pdf2, RooRealVar *x, TNamed *tnamed,
                 const char *canvasName = "pdfCanvas", const char *filename = "");
    void plotpedplot(RooAbsPdf *pdf, RooAbsPdf *pdf2, RooRealVar *x,
                     int iteration, int iteration2, TString filename);
    double ComputeStdDevNumerical(RooAbsPdf *pdf, RooRealVar *var, int nSteps = 1000);
    double ComputeMeanNumerical(RooAbsPdf *pdf, RooRealVar *var, int nSteps = 1000);

    RooRealVar *x;

    // Breit-Wigners (nominal and shifted)
    RooRealVar *bwmean;
    RooRealVar *width;
    RooBreitWigner *bw;

    RooRealVar *bwmean2;
    RooRealVar *width2;
    RooBreitWigner *bw2;

    // Dormant — see comments at top of file
    RooRealVar *bwgausmean;
    RooRealVar *bwgaussig;
    RooGaussian *bwGaus;

    RooRealVar *Gausmean;
    RooRealVar *Gaussigma;
    RooGaussian *Gaus;

    RooFFTConvPdf *GausGaus;
    RooFFTConvPdf *BWGaus;
};

inline bwgauss::bwgauss()
{
    x = new RooRealVar("x", "x", 50, 130);
    x->setBinning(RooBinning(10000, 50, 130), "cache");

    bwmean = new RooRealVar("bwmean", "bwmean", 91);
    width  = new RooRealVar("width", "width", 2.5);
    bw     = new RooBreitWigner("bw", "bw", *x, *bwmean, *width);

    bwgausmean = new RooRealVar("bwgausmean", "bwgausmean", 91);
    bwgaussig  = new RooRealVar("bwgaussig", "bwgaussig", 2.5 / 2.355);
    bwGaus     = new RooGaussian("bwGaus", "bwGaus", *x, *bwgausmean, *bwgaussig);

    Gausmean  = new RooRealVar("Gausmean", "Gausmean", 0);
    Gaussigma = new RooRealVar("Gaussigma", "Gaussigma", 0.6);
    Gaus      = new RooGaussian("Gaus", "Gaus", *x, *Gausmean, *Gaussigma);
}

inline bwgauss::bwgauss(double bwmean1, double bwwidth1, double secondbwmean, double secondbwwidth)
{
    x = new RooRealVar("x", "x", 50, 130);
    x->setBinning(RooBinning(10000, 50, 130), "cache");

    bwmean = new RooRealVar("bwmean", "bwmean", bwmean1);
    width  = new RooRealVar("width", "width", bwwidth1);
    bw     = new RooBreitWigner("bw", "bw", *x, *bwmean, *width);

    bwmean2 = new RooRealVar("bwmean2", "bwmean2", secondbwmean);
    width2  = new RooRealVar("width2", "width2", secondbwwidth);
    bw2     = new RooBreitWigner("bw2", "bw2", *x, *bwmean2, *width2);
}

inline double bwgauss::ComputeMeanNumerical(RooAbsPdf *pdf, RooRealVar *var, int nSteps)
{
    if (!pdf || !var || nSteps <= 0) {
        std::cerr << "Invalid input: PDF, variable, or number of steps." << std::endl;
        return -1.0;
    }
    double xMin = var->getMin();
    double xMax = var->getMax();
    double stepSize = (xMax - xMin) / nSteps;

    double mean = 0.0;
    double norm = 0.0;
    for (int i = 0; i <= nSteps; ++i) {
        double xv = xMin + i * stepSize;
        var->setVal(xv);
        double pdfVal = pdf->getVal(*var);
        double weight = pdfVal * stepSize;
        mean += weight * xv;
        norm += weight;
    }
    mean /= norm;
    return mean;
}

inline double bwgauss::ComputeStdDevNumerical(RooAbsPdf *pdf, RooRealVar *var, int nSteps)
{
    if (!pdf || !var || nSteps <= 0) {
        std::cerr << "Invalid input: PDF, variable, or number of steps." << std::endl;
        return -1.0;
    }
    double xMin = var->getMin();
    double xMax = var->getMax();
    double stepSize = (xMax - xMin) / nSteps;

    double variance = 0.0;
    double norm = 0.0;
    double mean = ComputeMeanNumerical(pdf, var, nSteps);

    for (int i = 0; i <= nSteps; ++i) {
        double xv = xMin + i * stepSize;
        var->setVal(xv);
        double pdfVal = pdf->getVal(*var);
        double weight = pdfVal * stepSize;
        variance += weight * (xv - mean) * (xv - mean);
        norm += weight;
    }
    variance /= norm;
    return std::sqrt(variance);
}

inline RooFFTConvPdf *bwgauss::dofftconvolution(RooAbsPdf *pdf1, RooAbsPdf *pdf2, RooRealVar *x)
{
    return new RooFFTConvPdf("temp", "temp", *x, *pdf1, *pdf2);
}

inline double bwgauss::findMaxValue(RooAbsPdf *pdf, RooRealVar *x)
{
    double maxVal = -1.0;
    double step = (x->getMax() - x->getMin()) / 10000.0;
    for (double xx = x->getMin(); xx <= x->getMax(); xx += step) {
        x->setVal(xx);
        double val = pdf->getVal();
        if (val > maxVal) maxVal = val;
    }
    return maxVal;
}

inline double bwgauss::findFWHM(RooAbsPdf *pdf, RooRealVar *x)
{
    double maxVal = findMaxValue(pdf, x);
    double halfMax = maxVal / 2.0;

    double xLow = x->getMin();
    double xHigh = x->getMax();
    double step = (xHigh - xLow) / 10000.0;

    bool foundLow = false;
    double lowerBound = xLow, upperBound = xHigh;
    for (double xx = xLow; xx <= xHigh; xx += step) {
        x->setVal(xx);
        double val = pdf->getVal();
        if (!foundLow && val >= halfMax) {
            lowerBound = xx;
            foundLow = true;
        }
        if (foundLow && val < halfMax) {
            upperBound = xx;
            break;
        }
    }
    return upperBound - lowerBound;
}

// Writes the ratio (pdf2 / pdf) as a TF1 under name `canvasName` into `filename`.
// The TNamed `tnamed` is also written into the file as metadata.
inline void bwgauss::plotPdf(RooAbsPdf *pdf, RooAbsPdf *pdf2, RooRealVar *x,
                              TNamed *tnamed, const char *canvasName, const char *filename)
{
    RooFormulaVar *ratio = CreateRatio(pdf2, pdf, x);
    TF1 *ratioTF1 = ratio->asTF(*x);

    TFile *file = new TFile(filename, "UPDATE");
    file->cd();
    ratioTF1->Write(canvasName, 2);
    tnamed->Write("", 2);
    file->Close();
}

inline RooFormulaVar *bwgauss::CreateRatio(const RooAbsPdf *pdf1, const RooAbsPdf *pdf2, RooRealVar *x)
{
    RooArgList pdfs;
    pdfs.add(*pdf1);
    pdfs.add(*pdf2);
    return new RooFormulaVar("ratio", "Ratio PDF", "@0/@1", pdfs);
}

// Writes pdf, pdf2, and their ratio TF1s to `filename` under indexed names.
// Used by the pedagogical / sandbox scripts in the old folder (not migrated).
inline void bwgauss::plotpedplot(RooAbsPdf *pdf, RooAbsPdf *pdf2, RooRealVar *x,
                                  int iteration, int iteration2, TString filename)
{
    RooFormulaVar *ratio = CreateRatio(pdf2, pdf, x);
    TF1 *ratioTF1     = ratio->asTF(*x);
    TF1 *pdf_pdg      = pdf->asTF(*x);
    TF1 *pdf_modified = pdf2->asTF(*x);

    TFile *f1 = new TFile(filename, "UPDATE");
    f1->cd();
    pdf_pdg->Write("pdf_pdg", 2);
    pdf_modified->Write(Form("pdf_modified_%i_%i", iteration, iteration2), 2);
    ratioTF1->Write(Form("ratioTF1_%i_%i", iteration, iteration2), 2);
    f1->Close();
}

// =============================================================================
// make_pp_mc_v1 — STANDALONE CLOSURE STUDY (not part of the pipeline)
// =============================================================================
// Builds the full-chain ("v1 nominal") pp MC inclusive mass spectrum that the
// PbPb closure template is fit against. Based on the iso study's
// get_pp_mc_signal_variants.C (v1 leg only), with inputs rewired to the
// canonical Zanalysis chain:
//
//   samples : combined_pp_MC_May_21.root   (main,      gen mass [0, 120))
//             combined_pp_mc_120_200.root  (off-shell, gen mass [120, 200))
//   weight  : Gen_weight x (xsec/sumW) x 2D pT-y reweight x 1/eff
//   2D pT-y : FA_2D_ratio_mc from output/pbpb/rootfile/mc_pTratio.root
//             (canonical stage-09 output — NOT the iso study's
//              pT_ratio_iso_X.root / FA_2D_ratio_mc_iso; see CLAUDE.md §10)
//   eff     : eff_noSF_0.0_100.0 from output/pbpb/rootfile/mc_eff.root
//
// Branch conventions (see pp/signal_mc.C:253-256):
//   - The reco mass is Reco_QQ_4mom->M() — the correct reco-level choice.
//   - The main/off-shell partition uses Gen_QQ_4mom->M(), the PRE-FSR
//     resonance mass. That is deliberate: the two samples were sliced at
//     generation on the pre-FSR mass, so partitioning on the same variable
//     avoids double counting / gaps at the 120 GeV boundary. Do NOT use
//     Gen_QQ_4mom as "the gen mass" for anything resolution-like — the
//     post-FSR gen mass is the sum of the two gen daughter muons.
//
// Output: output/closure/pp_mc_v1.root, key h_v1_nominal (120 bins, 60-120)
// Run:    cd closure && root -b -q -l 'make_pp_mc_v1.C+'
// =============================================================================

#include "../pp/ppmc.h"
#include "../pp/paths.h"
#include "paths.h"

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TEfficiency.h"
#include "TLorentzVector.h"
#include "TSystem.h"

#include <iostream>
#include <chrono>

// Same lookup as the iso study / pbpb MC_18::getEfficiency: nearest-bin
// efficiency at (y, pT), unit weight when the bin is empty.
static double getEfficiency(TEfficiency *e, double y, double pt)
{
   if (!e) return 1.0;
   const TH1 *h = e->GetTotalHistogram();
   int bx = h->GetXaxis()->FindFixBin(y);
   int by = h->GetYaxis()->FindFixBin(pt);
   int gbin = h->GetBin(bx, by);
   double v = e->GetEfficiency(gbin);
   return (v > 0) ? v : 1.0;
}

void make_pp_mc_v1()
{
   auto start = std::chrono::high_resolution_clock::now();
   TH1::SetDefaultSumw2();

   // ---- inputs ----
   struct MCSample {
      const char *file;
      double      genMin;
      double      genMax;
      bool        takeUnmatched;
      double      scale;       // = xsec / sumW
   };
   const double xsec_main = 2.116e+03;
   const double xsec_off  = 2.058e+01;
   const double sumW_main = 6.349165e+09;
   const double sumW_off  = 2.059018e+06;
   const MCSample samples[] = {
      { "/Users/zhenghuang/ROOTFILES/combined_pp_MC_May_21.root",  0.0,   120.0, true,  xsec_main / sumW_main },
      { "/Users/zhenghuang/ROOTFILES/combined_pp_mc_120_200.root", 120.0, 200.0, false, xsec_off  / sumW_off  },
   };

   // 2D pT-y reweight (canonical stage-09 output)
   TFile *pT_mc_weight   = TFile::Open(PP_PBPB_OUTPUT_DIR + "mc_pTratio.root", "READ");
   TH2D  *pT_y_weight_FA = (pT_mc_weight && !pT_mc_weight->IsZombie())
                              ? (TH2D *)pT_mc_weight->Get("FA_2D_ratio_mc")
                              : nullptr;
   if (!pT_y_weight_FA) {
      std::cerr << "[ERROR] cannot load FA_2D_ratio_mc from "
                << PP_PBPB_OUTPUT_DIR << "mc_pTratio.root — run stage 09 first\n";
      return;
   }

   // TnP efficiency (no-SF variant for MC)
   TFile *eff_f1 = TFile::Open(PP_PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
   TEfficiency *e_eff = (eff_f1 && !eff_f1->IsZombie())
                           ? (TEfficiency *)eff_f1->Get("eff_noSF_0.0_100.0")
                           : nullptr;
   if (!e_eff) {
      std::cerr << "[ERROR] cannot load eff_noSF_0.0_100.0 from "
                << PP_PBPB_OUTPUT_DIR << "mc_eff.root — run stage 01 first\n";
      return;
   }

   // ---- output histogram: same binning as the templates ----
   TH1D *h_v1_nominal = new TH1D("h_v1_nominal",
                                 "v1 nominal (full chain); m_{#mu#mu} (GeV); events",
                                 120, 60, 120);

   // ---- event loop ----
   for (size_t s_idx = 0; s_idx < sizeof(samples) / sizeof(samples[0]); ++s_idx) {
      const auto &sample = samples[s_idx];

      TFile *fIn = TFile::Open(sample.file, "READ");
      if (!fIn || fIn->IsZombie()) {
         std::cerr << "[ERROR] cannot open " << sample.file << " — skipping\n";
         if (fIn) fIn->Close();
         continue;
      }
      TTree *tree = nullptr;
      fIn->GetObject("hionia/myTree", tree);
      ppmc *s = new ppmc(tree);

      Long64_t totalEntries = s->fChain->GetEntries();
      std::cout << "\n*** sample[" << s_idx << "] = " << sample.file
                << "  entries = " << totalEntries << "\n";

      for (Long64_t i = 0; i < totalEntries; ++i) {
         Long64_t centry = s->LoadTree(i);
         if (centry < 0) break;
         s->fChain->GetEntry(i);

         if ((i % 100000) == 0) {
            auto now = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = now - start;
            double remaining = elapsed.count() * (totalEntries - i) / (i + 1);
            std::cout << "Progress: " << 100.0 * i / totalEntries << "%  ETA "
                      << static_cast<int>(remaining) << "s\r" << std::flush;
         }

         if (TMath::Abs(s->zVtx) > 15) continue;

         for (int j = 0; j < s->Reco_QQ_size; ++j) {
            TLorentzVector *Z   = (TLorentzVector *)s->Reco_QQ_4mom->At(j);
            int idxPl           = s->Reco_QQ_mupl_idx[j];
            int idxMi           = s->Reco_QQ_mumi_idx[j];
            TLorentzVector *muP = (TLorentzVector *)s->Reco_mu_4mom->At(idxPl);
            TLorentzVector *muM = (TLorentzVector *)s->Reco_mu_4mom->At(idxMi);

            double mass = Z->M();   // reco mass from Reco_QQ_4mom (correct branch)
            if (mass < 60 || mass > 120)                         continue;
            if (s->Reco_QQ_VtxProb[j] < 0.001)                   continue;
            if (TMath::Abs(Z->Rapidity()) > 2.4)                 continue;
            if (muP->Pt() < 20 || muM->Pt() < 20)                continue;
            if (TMath::Abs(muP->Eta()) > 2.4 || TMath::Abs(muM->Eta()) > 2.4) continue;
            if (!s->Reco_mu_isTightCutBased[idxPl] || !s->Reco_mu_isTightCutBased[idxMi]) continue;
            if (s->Reco_mu_charge[idxPl] == s->Reco_mu_charge[idxMi]) continue;   // OS

            float aco = 1.0 - TMath::Abs(TMath::ACos(TMath::Cos(muP->Phi() - muM->Phi()))) / TMath::Pi();
            if (Z->Pt() < 1.25 && aco < 0.001) continue;

            // ---- gen matching + pre-FSR partition (see header comment) ----
            int  gen_idx       = s->Reco_QQ_whichGen[j];
            bool isgenmatching = (gen_idx >= 0 && gen_idx < s->Gen_QQ_size);
            bool pass_partition;
            if (isgenmatching) {
               TLorentzVector *Zg = (TLorentzVector *)s->Gen_QQ_4mom->At(gen_idx);
               const double gen_mass = Zg->M();   // pre-FSR resonance, matches sample slicing
               pass_partition = (gen_mass >= sample.genMin && gen_mass < sample.genMax);
            } else {
               pass_partition = sample.takeUnmatched;
            }
            if (!pass_partition) continue;

            // ---- per-event weight: Gen_weight x scale x 2D reweight x 1/eff ----
            const double eff            = getEfficiency(e_eff, Z->Rapidity(), Z->Pt());
            const double FA_pTweight_2D = pT_y_weight_FA->GetBinContent(
                                             pT_y_weight_FA->FindBin(Z->Rapidity(), Z->Pt()));
            const double genweight_term = s->Gen_weight * sample.scale;

            h_v1_nominal->Fill(mass, genweight_term * FA_pTweight_2D / eff);
         }
      } // entry loop

      // ppmc dtor closes the file — don't also Close().
      delete s;
      fIn = nullptr;
   } // sample loop
   std::cout << std::endl;

   // ---- write out ----
   gSystem->mkdir(CLOSURE_OUTPUT_DIR, kTRUE);
   const TString outPath = CLOSURE_OUTPUT_DIR + "pp_mc_v1.root";
   TFile *out = new TFile(outPath, "RECREATE");
   out->cd();
   h_v1_nominal->Write("", 2);
   out->Close();

   std::cout << "[make_pp_mc_v1] wrote " << outPath << "\n";
   std::cout << "  v1 nominal integral = " << h_v1_nominal->Integral("width") << "\n";
}

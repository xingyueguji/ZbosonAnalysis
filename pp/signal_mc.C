// =============================================================================
// signal_mc  (was ~/pp_18/skimmc.C + ~/pp_18/ppmc.C::Loop)
// =============================================================================
// Walkthrough stage 08. Reads the pp Z→μμ signal-MC ntuple, applies the FA
// kinematic selection, and fills inclusive + per-phi-bin mass histograms
// with three reweighting choices: 2D pT-y (nominal), 1D pT
// (Nominal_1DpT variant), and no reweighting (sanity reference).
//
// Note: this stage only produces the **nominal-aco** fills. The acoUp /
// acoDown variants are not built here; the systematic-variants chain reads
// the data-side ratios from pp/data_skim.C for those.
//
// Migrated changes vs ~/pp_18/{skimmc.C, ppmc.C}:
//   - TH1::SetDefaultSumw2() added before any histogram is created (fixes
//     the 11-TH1D sumw2 gap from the pp_18 audit; pT weights are ~1 in
//     bulk and ~0.9–1.1 in tails, so the error bias here is small but
//     real). See pp/TODO_sumw2.md.
//   - The unused isEtacutPassed local (barrel-only relic) is dropped — Z
//     analysis is FA-only (|η| < 2.4).
//   - The misspelled local variable FA_noimnal_phi_plus_inclusive_… is
//     renamed to FA_nominal_…; the ROOT histogram name itself was already
//     correct, so downstream readers are unaffected.
//   - The diagnostic-only TCanvas + SaveAs + cout block at the end of
//     ppmc.C is dropped (pbpb stages don't write diagnostic PNGs either).
//   - getWeightFromHist (a 1-line TF1::Eval wrapper) is inlined.
//   - Loop body lifted out of ppmc::Loop into this free function, to match
//     the pbpb/data_skim.C / pp/data_skim.C pattern.
//   - Paths now go through pp/paths.h:
//        * read mc_pTratio.root ← $ZANALYSIS/output/pbpb/rootfile/
//          (written by pp/reweight_{1d,2d}_mc.C — stage 09).
//        * write mc_signal.root → $ZANALYSIS/output/pp/rootfile/
//        * append pp MC pT spectra (mc_pp_pT, mc_pp_pT_y) into the shared
//          mc_pTratio.root in the pbpb output dir, mirroring how
//          pbpb/backgrounds.C appends mc_PbPb_pT{,_y}. With this in place,
//          mc_pTratio.root is fully produced by stages 02 + 08 — no manual
//          seed from ~/ZBoson_18/rootfile/ is needed.
// =============================================================================

#include "ppmc.h"
#include "paths.h"
#include "iso_config.h"   // kRelIsoCut + RelIsoPF() — iso cut is OFF by default

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TLorentzVector.h"
#include "TSystem.h"

#include <iostream>

// Map phi ∈ [-π, π] into one of `nbins` equal-width bins.
static Int_t GetPhiBin(double phi, const int nbins)
{
   while (phi <= -TMath::Pi()) phi += 2 * TMath::Pi();
   while (phi >   TMath::Pi()) phi -= 2 * TMath::Pi();

   const double xmin  = -TMath::Pi();
   const double xmax  =  TMath::Pi();
   const double width = (xmax - xmin) / nbins;

   int bin = static_cast<int>((phi - xmin) / width);
   if (bin < 0)       bin = 0;
   if (bin >= nbins) {
      bin = nbins - 1;
      std::cout << "Max range exceeded? you should not be able to see this" << std::endl;
   }
   return bin;
}

void signal_mc()
{
   TH1::SetDefaultSumw2();
   gSystem->mkdir(PP_OUTPUT_DIR, kTRUE);

   // Note: this stage uses 16 phi bins (vs the 8 used in pp/data_skim.C).
   // Kept at 16 to preserve behavior — the per-phi-bin MC distributions
   // feed a finer phi-resolution study on the MC side.
   const int number_phi_bins = 16;

   ppmc *s = new ppmc();
   TTree *fChain = s->fChain;
   if (fChain == 0) {
      std::cout << "ERROR: input chain is empty" << std::endl;
      return;
   }

   // --- Mass histograms (inclusive variants) ---------------------------------
   TH1D *FA_nominal_inclusive       = new TH1D("pp_mc_FA_nominal_inclusive",       "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_1D_pT = new TH1D("pp_mc_FA_nominal_inclusive_1D_pT", "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_no_pT = new TH1D("pp_mc_FA_nominal_inclusive_no_pT", "", 120, 60, 120);

   // --- m_gen − m_reco resolution (gen-matched candidates only) --------------
   // Same selection + nominal 2D-pT weight as FA_nominal_inclusive. Plotted by
   // the standalone pp/plot_gen_minus_reco.C alongside the PbPb companion.
   TH1D *FA_gen_minus_reco = new TH1D("pp_mc_FA_gen_minus_reco", "", 400, -10, 10);

   // --- pT spectra (kept for downstream reweighting comparisons) ------------
   TH1D *pT_spec_pp_FA = new TH1D("pT_spec_pp_FA", "", 200, 0, 200);
   const double x_edges[] = {-2.4, -2.1, -1.8, -1.5, -1.2, -0.9, -0.6, -0.3,
                              0.0,  0.3,  0.6,  0.9,  1.2,  1.5,  1.8,  2.1, 2.4};
   const double y_edges[] = {0.0, 1.0, 3.0, 5.0, 10.0, 20.0, 40.0, 70.0, 200.0};
   const int nx = sizeof(x_edges) / sizeof(double) - 1;
   const int ny = sizeof(y_edges) / sizeof(double) - 1;
   TH2D *pT_y_spec_pp_FA = new TH2D("pT_y_spec_pp_FA",
                                    "pT vs y (variable bins)",
                                    nx, x_edges,
                                    ny, y_edges);

   // --- Per-phi-bin histograms (raw + inclusive companions) ------------------
   TH1D *FA_nominal_phi_plus[number_phi_bins];
   TH1D *FA_nominal_phi_plus_1D_pT[number_phi_bins];
   TH1D *FA_nominal_phi_plus_without_pT_reweight[number_phi_bins];
   for (int i = 0; i < number_phi_bins; i++) {
      FA_nominal_phi_plus[i]                     = new TH1D(Form("pp_mc_FA_nominal_phi_plus_%i", i),                     "", 120, 60, 120);
      FA_nominal_phi_plus_1D_pT[i]               = new TH1D(Form("pp_mc_FA_nominal_phi_plus_1D_pT_%i", i),               "", 120, 60, 120);
      FA_nominal_phi_plus_without_pT_reweight[i] = new TH1D(Form("pp_mc_FA_nominal_phi_plus_without_pT_reweight_%i", i), "", 120, 60, 120);
   }
   TH1D *FA_nominal_phi_plus_inclusive                     = new TH1D("pp_mc_FA_nominal_phi_plus_inclusive",                     "", 120, 60, 120);
   TH1D *FA_nominal_phi_plus_inclusive_1D_pT               = new TH1D("pp_mc_FA_nominal_phi_plus_inclusive_1D_pT",               "", 120, 60, 120);
   TH1D *FA_nominal_phi_plus_inclusive_without_pT_reweight = new TH1D("pp_mc_FA_nominal_phi_plus_inclusive_without_pT_reweight", "", 120, 60, 120);

   // --- pT reweighting from the MC pT ratio file -----------------------------
   // Both keys are produced by stage 09 (pp/reweight_{1d,2d}_mc.C). On a
   // virgin first run they may not exist yet; we fall back to unit weights
   // and expect the user to re-run this stage after stage 09 converges.
   TFile *pT_PbPb_mc_weight = TFile::Open(PP_PBPB_OUTPUT_DIR + "mc_pTratio.root", "READ");
   TF1  *pTweight_FA    = nullptr;
   TH2D *pT_y_weight_FA = nullptr;
   if (pT_PbPb_mc_weight && !pT_PbPb_mc_weight->IsZombie()) {
      pTweight_FA    = (TF1  *)pT_PbPb_mc_weight->Get("FA_ratio_fit");
      pT_y_weight_FA = (TH2D *)pT_PbPb_mc_weight->Get("FA_2D_ratio_mc");
   }
   const bool have_weights = (pTweight_FA != nullptr && pT_y_weight_FA != nullptr);
   if (!have_weights) {
      std::cout << "[pp/signal_mc] FA_ratio_fit / FA_2D_ratio_mc not in "
                   "mc_pTratio.root yet — first iteration, using weight = 1. "
                   "Re-run this stage after stage 09 to apply real pT weights."
                << std::endl;
   }

   // ==========================================================================
   // Event loop
   // ==========================================================================
   Long64_t nentries = fChain->GetEntriesFast();
   Long64_t nbytes = 0, nb = 0;

   for (Long64_t jentry = 0; jentry < nentries; jentry++) {
      Long64_t ientry = s->LoadTree(jentry);
      if (ientry < 0) break;
      nb = fChain->GetEntry(jentry);
      nbytes += nb;

      if (jentry % 100000 == 0) {
         double percentage = 100.0 * jentry / nentries;
         std::cout << "Progress: " << percentage << "% completed\r" << std::flush;
      }

      // Event selection.
      if (abs(s->zVtx) > 15) continue;

      // Loop over reco dimuon pairs.
      for (int znum = 0; znum < s->Reco_QQ_size; znum++) {
         Int_t muonindexplus  = s->Reco_QQ_mupl_idx[znum];
         Int_t muonindexminus = s->Reco_QQ_mumi_idx[znum];

         Int_t nZs = s->Reco_QQ_4mom->GetEntriesFast();
         if (nZs != s->Reco_QQ_size)
            std::cout << "Error: Reco_QQ_Size != size of TClonesArray" << std::endl;

         TLorentzVector *Z_momentum         = (TLorentzVector *)s->Reco_QQ_4mom->At(znum);
         TLorentzVector *muonplus_momentum  = (TLorentzVector *)s->Reco_mu_4mom->At(muonindexplus);
         TLorentzVector *muonminus_momentum = (TLorentzVector *)s->Reco_mu_4mom->At(muonindexminus);

         // Z cuts
         if (Z_momentum->M() < 60 || Z_momentum->M() > 120) continue;
         if (s->Reco_QQ_VtxProb[znum] < 0.001) continue;
         if (abs(Z_momentum->Rapidity()) > 2.4) continue;

         // Muon cuts (FA: |eta| < 2.4)
         if (muonplus_momentum->Pt() < 20 || muonminus_momentum->Pt() < 20) continue;
         if (abs(muonplus_momentum->Eta()) > 2.4 || abs(muonminus_momentum->Eta()) > 2.4) continue;

         // Opposite-sign requirement
         Bool_t isOppositeSign = s->Reco_mu_charge[muonindexplus] != s->Reco_mu_charge[muonindexminus];
         if (!isOppositeSign) {
            if (s->Reco_QQ_sign[znum] == 0)
               std::cout << "You should never see this, charge matching failed!!!!" << std::endl;
            continue;
         }

         if (s->Reco_mu_isTightCutBased[muonindexplus] != 1 ||
             s->Reco_mu_isTightCutBased[muonindexminus] != 1) {
            std::cout << "we have a case that does not pass tightID selection" << std::endl;
         }

         const Double_t ZMass = Z_momentum->M();

         // pT reweighting weights (1D + 2D); fall back to 1 on first iteration
         // when stage-09 outputs are not yet in the file (see have_weights above).
         const double FA_pTweight_1D = have_weights ? pTweight_FA->Eval(Z_momentum->Pt()) : 1.0;
         const double FA_pTweight_2D = have_weights
            ? pT_y_weight_FA->GetBinContent(pT_y_weight_FA->FindBin(Z_momentum->Rapidity(), Z_momentum->Pt()))
            : 1.0;

         // Acoplanarity cut (nominal threshold only — MC doesn't build aco
         // up/down variants; those are only on the data side).
         float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(
                                  muonplus_momentum->Phi() - muonminus_momentum->Phi()))) / TMath::Pi();
         if (Z_momentum->Pt() < 1.25 && acoplanarity < 0.001) continue;

         // ---- Optional PF relative-isolation cut on both muons -----------------
         // Off by default; mirrors the data-side block in pp/data_skim.C so
         // both sides flip together via pp/iso_config.h. To enable: set
         // kRelIsoCut in iso_config.h to a physical value AND uncomment the
         // block below. The MC side has no companion anti-iso histos — if you
         // want them, add them by analogy with pp/data_skim.C.
         //
         // {
         //    const double relIsoPlus  = RelIsoPF(muonindexplus,
         //                                         muonplus_momentum->Pt(),
         //                                         s->Reco_mu_PFChIso,
         //                                         s->Reco_mu_PFNeuIso,
         //                                         s->Reco_mu_PFPhoIso,
         //                                         s->Reco_mu_PFPUIso);
         //    const double relIsoMinus = RelIsoPF(muonindexminus,
         //                                         muonminus_momentum->Pt(),
         //                                         s->Reco_mu_PFChIso,
         //                                         s->Reco_mu_PFNeuIso,
         //                                         s->Reco_mu_PFPhoIso,
         //                                         s->Reco_mu_PFPUIso);
         //    if (relIsoPlus >= kRelIsoCut || relIsoMinus >= kRelIsoCut) continue;
         // }

         const Int_t phibin = GetPhiBin(muonplus_momentum->Phi(), number_phi_bins);

         pT_spec_pp_FA  ->Fill(Z_momentum->Pt(),                              1.0);
         pT_y_spec_pp_FA->Fill(Z_momentum->Rapidity(), Z_momentum->Pt(),      1.0);

         FA_nominal_inclusive                              ->Fill(ZMass, FA_pTweight_2D);
         FA_nominal_inclusive_1D_pT                        ->Fill(ZMass, FA_pTweight_1D);
         FA_nominal_inclusive_no_pT                        ->Fill(ZMass, 1.0);

         FA_nominal_phi_plus_inclusive                     ->Fill(ZMass, FA_pTweight_2D);
         FA_nominal_phi_plus_inclusive_1D_pT               ->Fill(ZMass, FA_pTweight_1D);
         FA_nominal_phi_plus_inclusive_without_pT_reweight ->Fill(ZMass, 1.0);

         FA_nominal_phi_plus[phibin]                       ->Fill(ZMass, FA_pTweight_2D);
         FA_nominal_phi_plus_1D_pT[phibin]                 ->Fill(ZMass, FA_pTweight_1D);
         FA_nominal_phi_plus_without_pT_reweight[phibin]   ->Fill(ZMass, 1.0);

         // m_gen − m_reco: candidates without a gen match (whichGen < 0) skip.
         // The gen mass is rebuilt from the two gen daughter muons (post-FSR),
         // matching the PbPb definition (MC_18::Calc_Z_gen). Gen_QQ_4mom itself
         // is the pre-FSR resonance — using it would fold FSR into the tail.
         const Int_t genidx = s->Reco_QQ_whichGen[znum];
         if (genidx >= 0 && genidx < s->Gen_QQ_size) {
            const Int_t genmupl = s->Gen_QQ_mupl_idx[genidx];
            const Int_t genmumi = s->Gen_QQ_mumi_idx[genidx];
            const Int_t ngenmu  = s->Gen_mu_4mom->GetEntriesFast();
            if (genmupl >= 0 && genmupl < ngenmu && genmumi >= 0 && genmumi < ngenmu) {
               TLorentzVector *gen_mupl = (TLorentzVector *)s->Gen_mu_4mom->At(genmupl);
               TLorentzVector *gen_mumi = (TLorentzVector *)s->Gen_mu_4mom->At(genmumi);
               FA_gen_minus_reco->Fill((*gen_mupl + *gen_mumi).M() - ZMass, FA_pTweight_2D);
            }
         }
      }  // dimuon loop
   }  // tree loop

   // ==========================================================================
   // Write outputs
   // ==========================================================================
   TFile *writeout = new TFile(PP_OUTPUT_DIR + "mc_signal.root", "UPDATE");
   writeout->cd();

   FA_nominal_inclusive      ->Write("pp_mc_inclusive_test_with_2D_reweight", 2);
   FA_nominal_inclusive_1D_pT->Write("pp_mc_inclusive_test_with_1D_reweight", 2);
   FA_nominal_inclusive_no_pT->Write("pp_mc_inclusive_test_with_no_reweight", 2);
   FA_gen_minus_reco         ->Write("", 2);

   for (int z = 0; z < number_phi_bins; z++) {
      FA_nominal_phi_plus[z]                     ->Write("", 2);
      FA_nominal_phi_plus_1D_pT[z]               ->Write("", 2);
      FA_nominal_phi_plus_without_pT_reweight[z] ->Write("", 2);
   }

   FA_nominal_phi_plus_inclusive                     ->Write("", 2);
   FA_nominal_phi_plus_inclusive_1D_pT               ->Write("", 2);
   FA_nominal_phi_plus_inclusive_without_pT_reweight ->Write("", 2);

   writeout->Close();

   // Append pp MC pT spectra into the shared mc_pTratio.root. pbpb-side
   // analogue is pbpb/backgrounds.C (opt==1), which writes mc_PbPb_pT{,_y}.
   // Stage 09 (pp/reweight_{1d,2d}_mc.C) reads all four histos and produces
   // the ratios + fits in this same file.
   TFile *ratio = new TFile(PP_PBPB_OUTPUT_DIR + "mc_pTratio.root", "UPDATE");
   ratio->cd();
   pT_spec_pp_FA  ->Write("mc_pp_pT",   2);
   pT_y_spec_pp_FA->Write("mc_pp_pT_y", 2);
   ratio->Close();
}

// =============================================================================
// data_skim  (was ~/pp_18/skimdata.C + ~/pp_18/SkimNew.C::Loop)
// =============================================================================
// Walkthrough stage 07. Reads the pp Z→μμ data ntuple, applies the FA
// kinematic selection, fills mass histograms per run-group (22 groups) plus
// per-phi-bin (8 bins) flattened distributions, with the systematic
// variants (Nominal, Nominal_1DpT, Nominal_nobk, Nominal_mass_range,
// AcoUp/AcoDown, tnpU/tnpD).
//
// Migrated changes vs ~/pp_18:
//   - TH1::SetDefaultSumw2() added before any histogram is created
//     (fixes the pp sumw2 gap — 26 TH1Ds, fills with 1/efficiency that can
//     reach ~3 in low-eff regions). See pp/TODO_sumw2.md.
//   - The unused isEtacutPassed local (barrel-only relic) is dropped — this
//     analysis is FA-only (|η| < 2.4).
//   - getWeightFromHist (a 1-line wrapper around TF1::Eval) is inlined.
//   - Loop body lifted out of SkimNew::Loop into this free function, to
//     match the pbpb/data_skim.C pattern.
//   - Paths now go through pp/paths.h:
//        * read mc_eff.root  ← $ZANALYSIS/output/pbpb/rootfile/  (new)
//        * read pT_file.root ← $ZANALYSIS/output/pbpb/rootfile/  (new)
//        * read cos fit      ← /Users/zhenghuang/pp_18/cos_fit_save/
//          (still in the untouched legacy folder)
//        * write data_file.root → $ZANALYSIS/output/pp/rootfile/
//        * append pp pT spectra → shared pT_file.root in the pbpb output dir
//          (UPDATE mode, same file pbpb/data_skim.C wrote to).
// =============================================================================

#include "SkimNew.h"
#include "paths.h"
#include "iso_config.h"   // kRelIsoCut + RelIsoPF() — iso cut is OFF by default

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TLorentzVector.h"
#include "TVector2.h"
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

void data_skim()
{
   TH1::SetDefaultSumw2();
   gSystem->mkdir(PP_OUTPUT_DIR, kTRUE);

   const int number_phi_bins = 8;

   // 22 run-group windows used to bin the data for run-by-run stability.
   const Double_t runupperlimit[22] = {320916, 321012, 321140, 321232, 321393, 321436,
                                       321735, 321820, 321909, 322014, 322118, 322319,
                                       322381, 322617, 323525, 323778, 324021, 324245,
                                       324772, 324897, 325001, 325175};
   const Double_t runlowerlimit[22] = {320500, 320917, 321051, 321149, 321233, 321396,
                                       321457, 321755, 321831, 321917, 322022, 322179,
                                       322322, 322407, 322625, 323526, 323790, 324022,
                                       324293, 324785, 324970, 325022};

   SkimNew *s = new SkimNew();
   s->ToggleBranches();
   TTree *fChain = s->fChain;
   if (fChain == 0) {
      std::cout << "ERROR: input chain is empty" << std::endl;
      return;
   }

   // --- Per-run-group histograms (one per systematic variant) -----------------
   TH1D *FA_nominal[22];
   TH1D *FA_AcoUp[22];
   TH1D *FA_AcoDown[22];
   TH1D *FA_tnpU[22];
   TH1D *FA_tnpD[22];
   TH1D *FA_mass_range[22];
   TH1D *FA_1D_pT[22];
   for (int i = 0; i < 22; i++) {
      FA_nominal[i]    = new TH1D(Form("FA_nominal_%i", i),    "", 120, 60, 120);
      FA_AcoUp[i]      = new TH1D(Form("FA_AcoUp_%i", i),      "", 120, 60, 120);
      FA_AcoDown[i]    = new TH1D(Form("FA_AcoDown_%i", i),    "", 120, 60, 120);
      FA_tnpU[i]       = new TH1D(Form("FA_tnpU_%i", i),       "", 120, 60, 120);
      FA_tnpD[i]       = new TH1D(Form("FA_tnpD_%i", i),       "", 120, 60, 120);
      FA_mass_range[i] = new TH1D(Form("FA_mass_range_%i", i), "", 80,  70, 110);
      FA_1D_pT[i]      = new TH1D(Form("FA_1D_pT_%i", i),      "", 120, 60, 120);
   }

   // --- Inclusive histograms --------------------------------------------------
   TH1D *FA_nominal_inclusive          = new TH1D("FA_nominal_inclusive",          "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_1D_pT    = new TH1D("FA_nominal_inclusive_1D_pT",    "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_no_pT    = new TH1D("FA_nominal_inclusive_no_pT",    "", 120, 60, 120);
   TH1D *FA_AcoUp_inclusive            = new TH1D("FA_AcoUp_inclusive",            "", 120, 60, 120);
   TH1D *FA_AcoDown_inclusive          = new TH1D("FA_AcoDown_inclusive",          "", 120, 60, 120);
   TH1D *FA_tnpU_inclusive             = new TH1D("FA_tnpU_inclusive",             "", 120, 60, 120);
   TH1D *FA_tnpD_inclusive             = new TH1D("FA_tnpD_inclusive",             "", 120, 60, 120);
   TH1D *FA_mass_range_inclusive       = new TH1D("FA_mass_range_inclusive",       "", 80,  70, 110);

   // ---- Anti-isolation companions (off by default; see pp/iso_config.h) -----
   // Uncomment these three (and the matching fills + writes below) when the
   // iso cut block in the event loop is enabled. They hold:
   //   _antiiso              — muons that FAIL the iso cut (with eff weight)
   //   _without_eff          — passing-iso muons but no 1/efficiency weight
   //   _antiiso_without_eff  — failing-iso muons, no 1/efficiency weight
   //
   // TH1D *FA_nominal_inclusive_antiiso             = new TH1D("FA_nominal_inclusive_antiiso",             "", 120, 60, 120);
   // TH1D *FA_nominal_inclusive_without_eff         = new TH1D("FA_nominal_inclusive_without_eff",         "", 120, 60, 120);
   // TH1D *FA_nominal_inclusive_antiiso_without_eff = new TH1D("FA_nominal_inclusive_antiiso_without_eff", "", 120, 60, 120);

   // --- pT spectra (written back to the shared pT_file.root in UPDATE mode) ---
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

   // --- Per-phi-bin histograms (raw + phi-flattened) --------------------------
   TH1D *FA_nominal_phi_plus[number_phi_bins];
   TH1D *FA_nominal_phi_plus_1D_pT[number_phi_bins];
   TH1D *FA_nominal_phi_plus_without_pT_reweight[number_phi_bins];

   TH1D *FA_nominal_phi_plus_flattened[number_phi_bins];
   TH1D *FA_nominal_phi_plus_1D_pT_flattened[number_phi_bins];
   TH1D *FA_nominal_phi_plus_without_pT_reweight_flattened[number_phi_bins];

   TH1D *FA_nominal_inclusive_flattened        = new TH1D("FA_nominal_inclusive_flattened",        "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_1D_pT_flattened  = new TH1D("FA_nominal_inclusive_1D_pT_flattened",  "", 120, 60, 120);
   TH1D *FA_nominal_inclusive_no_pT_flattened  = new TH1D("FA_nominal_inclusive_no_pT_flattened",  "", 120, 60, 120);

   for (int i = 0; i < number_phi_bins; i++) {
      FA_nominal_phi_plus[i]                              = new TH1D(Form("pp_FA_nominal_phi_plus_%i", i),                              "", 120, 60, 120);
      FA_nominal_phi_plus_1D_pT[i]                        = new TH1D(Form("pp_FA_nominal_phi_plus_1D_pT_%i", i),                        "", 120, 60, 120);
      FA_nominal_phi_plus_without_pT_reweight[i]          = new TH1D(Form("pp_FA_nominal_phi_plus_without_pT_reweight_%i", i),          "", 120, 60, 120);
      FA_nominal_phi_plus_flattened[i]                    = new TH1D(Form("pp_FA_nominal_phi_plus_flattened_%i", i),                    "", 120, 60, 120);
      FA_nominal_phi_plus_1D_pT_flattened[i]              = new TH1D(Form("pp_FA_nominal_phi_plus_1D_pT_flattened_%i", i),              "", 120, 60, 120);
      FA_nominal_phi_plus_without_pT_reweight_flattened[i] = new TH1D(Form("pp_FA_nominal_phi_plus_without_pT_reweight_flattened_%i", i), "", 120, 60, 120);
   }

   // --- Cosine modulation fit (used to flatten phi dependence of mass) --------
   TFile *f_fit_function = new TFile(PP_COS_FIT_DIR + "data.root", "READ");
   TF1 *t_pp_PbPb_data        = (TF1 *)f_fit_function->Get("pp_PbPb_data");
   TF1 *t_pp_PbPb_no_pT_data  = (TF1 *)f_fit_function->Get("pp_PbPb_no_pT_data");
   TF1 *t_pp_PbPb_1D_pT_data  = (TF1 *)f_fit_function->Get("pp_PbPb_1D_pT_data");

   // --- Efficiency tables (from pbpb stage 01) -------------------------------
   TFile *eff_f1 = new TFile(PP_PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
   TEfficiency *e          = (TEfficiency *)eff_f1->Get("eff_0.0_100.0");
   TEfficiency *e_up       = (TEfficiency *)eff_f1->Get("eff_U_0.0_100.0");
   TEfficiency *e_down     = (TEfficiency *)eff_f1->Get("eff_D_0.0_100.0");
   TEfficiency *e_acoup    = (TEfficiency *)eff_f1->Get("eff_Acoup_0.0_100.0");
   TEfficiency *e_acodown  = (TEfficiency *)eff_f1->Get("eff_Acodown_0.0_100.0");

   // --- pT reweighting from the shared pT_file.root --------------------------
   // Both keys are produced by stage 09 (pp/reweight_{1d,2d}.C). On a virgin
   // first run they may not exist yet; we fall back to unit weights and
   // expect the user to re-run this stage after stage 09 converges.
   TFile *pT_PbPb_weight = TFile::Open(PP_PBPB_OUTPUT_DIR + "pT_file.root", "READ");
   TF1  *pTweight_FA    = nullptr;
   TH2D *pT_y_weight_FA = nullptr;
   if (pT_PbPb_weight && !pT_PbPb_weight->IsZombie()) {
      pTweight_FA    = (TF1  *)pT_PbPb_weight->Get("FA_ratio_fit");
      pT_y_weight_FA = (TH2D *)pT_PbPb_weight->Get("FA_2D_ratio_data");
   }
   const bool have_weights = (pTweight_FA != nullptr && pT_y_weight_FA != nullptr);
   if (!have_weights) {
      std::cout << "[pp/data_skim] FA_ratio_fit / FA_2D_ratio_data not in "
                   "pT_file.root yet — first iteration, using weight = 1. "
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

         // Per-(y, pT) efficiencies (nominal + tnp + aco variations)
         double efficiency          = s->getEfficiency(e,         Z_momentum->Rapidity(), Z_momentum->Pt());
         double efficiency_U        = s->getEfficiency(e_up,      Z_momentum->Rapidity(), Z_momentum->Pt());
         double efficiency_D        = s->getEfficiency(e_down,    Z_momentum->Rapidity(), Z_momentum->Pt());
         double efficiency_acoup    = s->getEfficiency(e_acoup,   Z_momentum->Rapidity(), Z_momentum->Pt());
         double efficiency_acodown  = s->getEfficiency(e_acodown, Z_momentum->Rapidity(), Z_momentum->Pt());

         // Acoplanarity-based selection (three thresholds: nominal, up, down)
         float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(
                                  muonplus_momentum->Phi() - muonminus_momentum->Phi()))) / TMath::Pi();
         bool passesAco[3] = {1, 1, 1};
         if (Z_momentum->Pt() < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
         if (Z_momentum->Pt() < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
         if (Z_momentum->Pt() < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

         // pT reweighting weights (1D + 2D); fall back to 1 on first iteration
         // when stage-09 outputs are not yet in the file (see have_weights above).
         const double FA_pTweight_1D = have_weights ? pTweight_FA->Eval(Z_momentum->Pt()) : 1.0;
         const double FA_pTweight_2D = have_weights
            ? pT_y_weight_FA->GetBinContent(pT_y_weight_FA->FindBin(Z_momentum->Rapidity(), Z_momentum->Pt()))
            : 1.0;

         // ---- Optional PF relative-isolation cut on both muons -----------------
         // Off by default. To enable: set kRelIsoCut in pp/iso_config.h to a
         // physical value (e.g. 0.15) AND uncomment the block below AND the
         // anti-iso companions further down.
         //
         // bool passisolation = true;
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
         //    if (relIsoPlus >= kRelIsoCut || relIsoMinus >= kRelIsoCut)
         //       passisolation = false;
         // }

         // --- Inclusive fills --------------------------------------------------
         if (passesAco[0]) {
            const Int_t phibin = GetPhiBin(muonplus_momentum->Phi(), number_phi_bins);

            pT_spec_pp_FA  ->Fill(Z_momentum->Pt(),                              1.0 / efficiency);
            pT_y_spec_pp_FA->Fill(Z_momentum->Rapidity(), Z_momentum->Pt(),      1.0 / efficiency);

            FA_nominal_inclusive       ->Fill(ZMass, FA_pTweight_2D / efficiency);

            // ---- Anti-iso fills (paired with the iso block above) -------------
            // Uncomment when the iso cut is enabled. Splits the nominal
            // category into iso-passing vs iso-failing populations, with and
            // without efficiency weighting:
            //
            // if (passisolation) {
            //    FA_nominal_inclusive_without_eff        ->Fill(ZMass, FA_pTweight_2D);
            // } else {
            //    FA_nominal_inclusive_antiiso            ->Fill(ZMass, FA_pTweight_2D / efficiency);
            //    FA_nominal_inclusive_antiiso_without_eff->Fill(ZMass, FA_pTweight_2D);
            // }
            FA_tnpU_inclusive          ->Fill(ZMass, FA_pTweight_2D / efficiency_U);
            FA_tnpD_inclusive          ->Fill(ZMass, FA_pTweight_2D / efficiency_D);
            FA_mass_range_inclusive    ->Fill(ZMass, FA_pTweight_2D / efficiency);
            FA_nominal_inclusive_1D_pT ->Fill(ZMass, FA_pTweight_1D / efficiency);
            FA_nominal_inclusive_no_pT ->Fill(ZMass, 1.0            / efficiency);

            FA_nominal_phi_plus[phibin]                    ->Fill(ZMass, FA_pTweight_2D / efficiency);
            FA_nominal_phi_plus_1D_pT[phibin]              ->Fill(ZMass, FA_pTweight_1D / efficiency);
            FA_nominal_phi_plus_without_pT_reweight[phibin]->Fill(ZMass, 1.0            / efficiency);

            // Phi-flattened versions: subtract the cos(phi - phi0) modulation
            // (keep the mean by re-adding the constant term).
            const double phi = TVector2::Phi_mpi_pi(muonplus_momentum->Phi());

            const double a     = t_pp_PbPb_data->GetParameter(0);
            const double b     = t_pp_PbPb_data->GetParameter(1);
            const double phi0  = t_pp_PbPb_data->GetParameter(2);
            const double fphi  = a + b * cos(phi - phi0);
            const double mass_corr = ZMass - (fphi - a);
            FA_nominal_phi_plus_flattened[phibin]->Fill(mass_corr, FA_pTweight_2D / efficiency);
            FA_nominal_inclusive_flattened       ->Fill(mass_corr, FA_pTweight_2D / efficiency);

            const double a_no    = t_pp_PbPb_no_pT_data->GetParameter(0);
            const double b_no    = t_pp_PbPb_no_pT_data->GetParameter(1);
            const double phi0_no = t_pp_PbPb_no_pT_data->GetParameter(2);
            const double fphi_no = a_no + b_no * cos(phi - phi0_no);
            const double mass_corr_no_pT = ZMass - (fphi_no - a_no);
            FA_nominal_phi_plus_without_pT_reweight_flattened[phibin]->Fill(mass_corr_no_pT, 1.0 / efficiency);
            FA_nominal_inclusive_no_pT_flattened                      ->Fill(mass_corr_no_pT, 1.0 / efficiency);

            const double a_1D    = t_pp_PbPb_1D_pT_data->GetParameter(0);
            const double b_1D    = t_pp_PbPb_1D_pT_data->GetParameter(1);
            const double phi0_1D = t_pp_PbPb_1D_pT_data->GetParameter(2);
            const double fphi_1D = a_1D + b_1D * cos(phi - phi0_1D);
            const double mass_corr_1D_pT = ZMass - (fphi_1D - a_1D);
            FA_nominal_phi_plus_1D_pT_flattened[phibin]->Fill(mass_corr_1D_pT, 1.0 / efficiency);
            FA_nominal_inclusive_1D_pT_flattened       ->Fill(mass_corr_1D_pT, 1.0 / efficiency);
         }
         if (passesAco[1]) {
            FA_AcoUp_inclusive  ->Fill(ZMass, FA_pTweight_2D / efficiency_acoup);
         }
         if (passesAco[2]) {
            FA_AcoDown_inclusive->Fill(ZMass, FA_pTweight_2D / efficiency_acodown);
         }

         // --- Per-run-group fills (22 groups defined by runNb windows) -------
         for (int runindex = 0; runindex < 22; ++runindex) {
            if (s->runNb >= runlowerlimit[runindex] && s->runNb <= runupperlimit[runindex]) {
               if (passesAco[0]) {
                  FA_nominal[runindex]   ->Fill(ZMass, FA_pTweight_2D / efficiency);
                  FA_tnpU[runindex]      ->Fill(ZMass, FA_pTweight_2D / efficiency_U);
                  FA_tnpD[runindex]      ->Fill(ZMass, FA_pTweight_2D / efficiency_D);
                  FA_mass_range[runindex]->Fill(ZMass, FA_pTweight_2D / efficiency);
                  FA_1D_pT[runindex]     ->Fill(ZMass, FA_pTweight_1D / efficiency);
               }
               if (passesAco[1]) {
                  FA_AcoUp[runindex]  ->Fill(ZMass, FA_pTweight_2D / efficiency_acoup);
               }
               if (passesAco[2]) {
                  FA_AcoDown[runindex]->Fill(ZMass, FA_pTweight_2D / efficiency_acodown);
               }
            }
         }
      }  // dimuon loop
   }  // tree loop

   // ==========================================================================
   // Write outputs
   // ==========================================================================
   TFile *writeout = new TFile(PP_OUTPUT_DIR + "data_file.root", "UPDATE");
   writeout->cd();

   FA_nominal_inclusive          ->Write("", 2);
   FA_AcoUp_inclusive            ->Write("", 2);
   FA_AcoDown_inclusive          ->Write("", 2);
   FA_tnpU_inclusive             ->Write("", 2);
   FA_tnpD_inclusive             ->Write("", 2);
   FA_mass_range_inclusive       ->Write("", 2);
   FA_nominal_inclusive_1D_pT    ->Write("", 2);
   FA_nominal_inclusive_no_pT    ->Write("", 2);

   // ---- Anti-iso writes (paired with the iso block / declarations above) ----
   // FA_nominal_inclusive_antiiso             ->Write("", 2);
   // FA_nominal_inclusive_without_eff         ->Write("", 2);
   // FA_nominal_inclusive_antiiso_without_eff ->Write("", 2);

   for (int z = 0; z < number_phi_bins; z++) {
      FA_nominal_phi_plus[z]                              ->Write("", 2);
      FA_nominal_phi_plus_1D_pT[z]                        ->Write("", 2);
      FA_nominal_phi_plus_without_pT_reweight[z]          ->Write("", 2);
      FA_nominal_phi_plus_flattened[z]                    ->Write("", 2);
      FA_nominal_phi_plus_1D_pT_flattened[z]              ->Write("", 2);
      FA_nominal_phi_plus_without_pT_reweight_flattened[z]->Write("", 2);
   }

   FA_nominal_inclusive_flattened        ->Write("", 2);
   FA_nominal_inclusive_1D_pT_flattened  ->Write("", 2);
   FA_nominal_inclusive_no_pT_flattened  ->Write("", 2);

   for (int j = 0; j < 22; j++) {
      FA_nominal[j]   ->Write("", 2);
      FA_AcoUp[j]     ->Write("", 2);
      FA_AcoDown[j]   ->Write("", 2);
      FA_tnpU[j]      ->Write("", 2);
      FA_tnpD[j]      ->Write("", 2);
      FA_mass_range[j]->Write("", 2);
      FA_1D_pT[j]     ->Write("", 2);
   }

   writeout->Close();

   // Append pp pT spectra into the shared pT_file.root that lives in the
   // pbpb output dir (pbpb/data_skim.C writes the PbPb spectra to the same
   // file; the ratios stage reads both).
   TFile *pt_File = new TFile(PP_PBPB_OUTPUT_DIR + "pT_file.root", "UPDATE");
   pt_File->cd();
   pT_spec_pp_FA  ->Write("", 2);
   pT_y_spec_pp_FA->Write("", 2);
   pt_File->Close();
}

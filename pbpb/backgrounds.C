// =============================================================================
// backgrounds  (was get_all_bk_mc)
// =============================================================================
// Walkthrough stage 02. Skims the signal Z->mumu MC (opt=1), the W background
// (opt=2), or the ttbar background (opt=3), applies kinematic cuts, TnP and
// reweighting factors, and writes the resulting per-centrality FA mass
// histograms (nominal, AcoUp, AcoDown, mass_range, plus tau variants and a
// 16-bin phi split for the nominal selection).
//
// Migrated from ~/ZBoson_18/get_all_bk_mc.C — paths now reference pbpb/paths.h.
// =============================================================================

#include "MC_18.h"
#include "MuonTnP.h"
#include "MCReweight.h"
#include "ptReweightSpectrum.h"
#include "paths.h"

#include "TRandom3.h"
#include "TLorentzVector.h"
#include "TGraphAsymmErrors.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TMath.h"
#include "TComplex.h"
#include "TEfficiency.h"
#include "TSystem.h"

#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <chrono>

// opt 1 = signal MC, opt 2 = W, opt 3 = ttbar
void backgrounds(int opt = 1)
{
	const int number_phi_bins = 16;
	auto start = std::chrono::high_resolution_clock::now();
	TH1::SetDefaultSumw2();

	gSystem->Load(PBPB_HEADER_DIR + "libDict.so");
	gSystem->mkdir(PBPB_OUTPUT_DIR, kTRUE);

	MC_18 *s = new MC_18();

	MCReweight *vzRW = new MCReweight(
		(PBPB_WEIGHTS_DIR + "vzReweight.root").Data(),
		(PBPB_WEIGHTS_DIR + "centralityFlatteningWeight.root").Data());
	PtReweightSpectrum *spectrumRW = new PtReweightSpectrum(
		(PBPB_WEIGHTS_DIR + "ptSpectrumReweighting.root").Data());
	MuonTnP *tnp = new MuonTnP();

	if (opt == 1) { s->SetupRootfile(1, 1); s->SetupBranches(0); }
	if (opt == 2) { s->SetupRootfile(2, 1); s->SetupBranches(0); }
	if (opt == 3) { s->SetupRootfile(3, 1); s->SetupBranches(0); }

	TEfficiency *e[11];
	TEfficiency *e_acoup[11];
	TEfficiency *e_acodown[11];

	TFile *eff_f1 = new TFile(PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
	for (int i = 0; i < 11; i++) {
		e[i]         = (TEfficiency *)eff_f1->Get(Form("eff_noSF_%.1f_%.1f",         s->cenlowlimit[i], s->cenhighlimit[i]));
		e_acoup[i]   = (TEfficiency *)eff_f1->Get(Form("eff_noSF_Acoup_%.1f_%.1f",   s->cenlowlimit[i], s->cenhighlimit[i]));
		e_acodown[i] = (TEfficiency *)eff_f1->Get(Form("eff_noSF_Acodown_%.1f_%.1f", s->cenlowlimit[i], s->cenhighlimit[i]));
	}

	// Histogram setup
	TH1D *event_weight = new TH1D("event_weight", "event_weight", 1, 0, 1);
	TH1D *pT_spec_FA   = new TH1D("pT_spec_FA", "", 200, 0, 200);

	double x_edges[] = {-2.4, -2.1, -1.8, -1.5, -1.2, -0.9, -0.6, -0.3,
						0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4};
	double y_edges[] = {0.0, 1.0, 3.0, 5.0, 10.0, 20.0, 40.0, 70.0, 200.0};
	int nx = sizeof(x_edges) / sizeof(double) - 1;
	int ny = sizeof(y_edges) / sizeof(double) - 1;

	TH2D *pT_y_spec_FA = new TH2D("pT_y_spec_FA", "pT vs y (variable bins)",
								   nx, x_edges, ny, y_edges);

	TH1D *FA_nominal[11];
	TH1D *FA_AcoUp[11];
	TH1D *FA_AcoDown[11];
	TH1D *FA_mass_range[11];
	TH1D *FA_tau_nominal[11];
	TH1D *FA_tau_AcoUp[11];
	TH1D *FA_tau_AcoDown[11];
	TH1D *FA_tau_mass_range[11];
	TH1D *FA_nominal_phi_plus[number_phi_bins];
	TH1D *FA_aco[11];

	for (int i = 0; i < number_phi_bins; i++) {
		FA_nominal_phi_plus[i] = new TH1D(Form("PbPb_mc_FA_nominal_phi_plus_%i", i), "", 120, 60, 120);
	}

	// m_gen − m_reco for gen-matched Z candidates, centrality-inclusive
	// (cent slot 4 = 0-100%, the bin the analysis fits), weighted exactly
	// like the FA_nominal_4 fill. Signal MC only (opt==1); plotted by the
	// standalone pp/plot_gen_minus_reco.C alongside the pp companion.
	TH1D *FA_gen_minus_reco = new TH1D("PbPb_mc_FA_gen_minus_reco", "", 400, -10, 10);
	for (int i = 0; i < s->centarraysize; i++) {
		FA_nominal[i]        = new TH1D(Form("FA_nominal_%i", i),        "", 120, 60, 120);
		FA_AcoUp[i]          = new TH1D(Form("FA_AcoUp_%i", i),          "", 120, 60, 120);
		FA_AcoDown[i]        = new TH1D(Form("FA_AcoDown_%i", i),        "", 120, 60, 120);
		FA_mass_range[i]     = new TH1D(Form("FA_mass_range_%i", i),     "", 80,  70, 110);
		FA_aco[i]            = new TH1D(Form("FA_aco_%i", i),            "", 100, 0, 0.1);
		FA_tau_nominal[i]    = new TH1D(Form("FA_tau_nominal_%i", i),    "", 120, 60, 120);
		FA_tau_AcoUp[i]      = new TH1D(Form("FA_tau_AcoUp_%i", i),      "", 120, 60, 120);
		FA_tau_AcoDown[i]    = new TH1D(Form("FA_tau_AcoDown_%i", i),    "", 120, 60, 120);
		FA_tau_mass_range[i] = new TH1D(Form("FA_tau_mass_range_%i", i), "", 80,  70, 110);
	}

	std::cout << "entries is " << s->t1->GetEntries() << std::endl;

	for (int i = 0; i < s->t1->GetEntries(); i++) {
		double percentage = 100.0 * (i - 0) / (s->t1->GetEntries() - 0);
		if ((i - 0) % 1000 == 0) {
			auto now = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = now - start;
			double remaining_time = elapsed.count() * (s->t1->GetEntries() - i) / (i - 0 + 1);
			int hours   = static_cast<int>(remaining_time) / 3600;
			int minutes = (static_cast<int>(remaining_time) % 3600) / 60;
			int seconds = static_cast<int>(remaining_time) % 60;
			std::cout << "Progress: " << percentage << "% completed, "
					  << "Estimated time remaining: "
					  << hours << "h " << minutes << "m " << seconds << "s\r" << std::flush;
		}

		s->t1->GetEntry(i);

		// Event selection (hfCoincFilter2Th4=1, primaryVertexFilter=2,
		// clusterCompatibilityFilter=3)
		if (!(s->evtSel[1])) continue;
		if (!(s->evtSel[2])) continue;
		if (!(s->evtSel[3])) continue;
		if (abs(s->bestvtxZ) > 15) continue;

		int hiBin = s->getcentrality(3);

		float eventweight = vzRW->reweightFactor(s->bestvtxZ) * vzRW->reweightFactorCent(hiBin)
		                  * s->Ncoll[hiBin] * (s->weightLHE_gen->at(1080) / 10000.0);
		event_weight->Fill(0.5, eventweight);

		if (!(s->trigHLT[6])) continue;

		bool isTau = 0;
		for (unsigned int j = 0; j < s->candSize_gen; j++) {
			if (TMath::Abs(s->DecayID_gen[j]) == 23) {
				double ptWeight = spectrumRW->getReweightFactorMuon(s->pT_gen[j]);
				eventweight *= ptWeight;
				isTau = false;
				break;
			}
			if (TMath::Abs(s->DecayID_gen[j]) == 15) {
				isTau = 1;
				break;
			}
		}

		// Reco level
		for (unsigned int j = 0; j < s->candSize; j++) {
			if (s->mass[j] < s->masslowlimit || s->mass[j] > s->masshighlimit) continue;
			if (s->pTD1[j] < s->ptlowlimit) continue;
			if (s->pTD2[j] < s->ptlowlimit) continue;
			if (abs(s->EtaD1[j]) > 2.4) continue;
			if (abs(s->EtaD2[j]) > 2.4) continue;
			if (s->VtxProb[j] < 0.001) continue;
			if (abs(s->y[j]) > 2.4) continue;
			if (!(s->tightMuon1Cut(j, "POG") && s->tightMuon2Cut(j, "POG"))) continue;

			bool isDaughter1Trigger = s->trigMuon1->at(6).at(j); // 6 = HLT_HIL3Mu12
			bool isDaughter2Trigger = s->trigMuon2->at(6).at(j);
			if (!(isDaughter1Trigger || isDaughter2Trigger)) continue;

			bool isOppositeSign = s->chargeD1[j] != s->chargeD2[j];

			int centbinpositioncounter[11] = {};
			s->CentBinSearching(centbinpositioncounter, hiBin);

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(s->PhiD1[j] - s->PhiD2[j]))) / TMath::Pi();
			bool passesAco[3] = {1, 1, 1};
			if (s->pT[j] < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
			if (s->pT[j] < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
			if (s->pT[j] < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

			if (!isOppositeSign) continue;

			if (!isTau && passesAco[0]) {
				double efficiency = s->getEfficiency(e[10], s->y[j], s->pT[j]);
				pT_spec_FA  ->Fill(s->pT[j],            1.0 / efficiency * eventweight);
				pT_y_spec_FA->Fill(s->y[j], s->pT[j],   1.0 / efficiency * eventweight);

				Int_t phibin = s->GetPhiBin(s->PhiD1[j], number_phi_bins);
				FA_nominal_phi_plus[phibin]->Fill(s->mass[j], 1.0 / efficiency * eventweight);
			}

			if (opt == 1 && !isTau && passesAco[0] && centbinpositioncounter[4] != 0) {
				for (unsigned int g = 0; g < s->candSize_gen; g++) {
					if (s->RecIdx_gen[g] != (int)j) continue;
					double efficiency = s->getEfficiency(e[4], s->y[j], s->pT[j]);
					FA_gen_minus_reco->Fill(s->Calc_Z_gen(g) - s->mass[j], 1.0 / efficiency * eventweight);
					break;
				}
			}

			for (int k = 0; k < s->centarraysize; k++) {
				if (centbinpositioncounter[k] == 0) continue;

				if (!isTau) {
					FA_aco[k]->Fill(acoplanarity, 1.0 * eventweight);

					if (passesAco[0]) {
						double efficiency = s->getEfficiency(e[k], s->y[j], s->pT[j]);
						FA_nominal[k]   ->Fill(s->mass[j], 1.0 / efficiency * eventweight);
						FA_mass_range[k]->Fill(s->mass[j], 1.0 / efficiency * eventweight);
					}
					if (passesAco[1]) {
						double efficiency_acoup = s->getEfficiency(e_acoup[k], s->y[j], s->pT[j]);
						FA_AcoUp[k]->Fill(s->mass[j], 1.0 / efficiency_acoup * eventweight);
					}
					if (passesAco[2]) {
						double efficiency_acodown = s->getEfficiency(e_acodown[k], s->y[j], s->pT[j]);
						FA_AcoDown[k]->Fill(s->mass[j], 1.0 / efficiency_acodown * eventweight);
					}
				} else {
					if (passesAco[0]) {
						double efficiency = s->getEfficiency(e[k], s->y[j], s->pT[j]);
						FA_tau_nominal[k]   ->Fill(s->mass[j], 1.0 / efficiency * eventweight);
						FA_tau_mass_range[k]->Fill(s->mass[j], 1.0 / efficiency * eventweight);
					}
					if (passesAco[1]) {
						double efficiency_acoup = s->getEfficiency(e_acoup[k], s->y[j], s->pT[j]);
						FA_tau_AcoUp[k]->Fill(s->mass[j], 1.0 / efficiency_acoup * eventweight);
					}
					if (passesAco[2]) {
						double efficiency_acodown = s->getEfficiency(e_acodown[k], s->y[j], s->pT[j]);
						FA_tau_AcoDown[k]->Fill(s->mass[j], 1.0 / efficiency_acodown * eventweight);
					}
				}
			}
		}
	}

	TFile *histogram_file = nullptr;
	if (opt == 1) histogram_file = new TFile(PBPB_OUTPUT_DIR + "mc_signal.root", "UPDATE");
	if (opt == 2) histogram_file = new TFile(PBPB_OUTPUT_DIR + "mc_w.root",      "UPDATE");
	if (opt == 3) histogram_file = new TFile(PBPB_OUTPUT_DIR + "mc_tt.root",     "UPDATE");

	histogram_file->cd();
	event_weight->Write("", 2);

	for (int i = 0; i < s->centarraysize; i++) {
		FA_nominal[i]       ->Write("", 2);
		FA_AcoUp[i]         ->Write("", 2);
		FA_AcoDown[i]       ->Write("", 2);
		FA_tau_nominal[i]   ->Write("", 2);
		FA_tau_AcoUp[i]     ->Write("", 2);
		FA_tau_AcoDown[i]   ->Write("", 2);
		FA_mass_range[i]    ->Write("", 2);
		FA_tau_mass_range[i]->Write("", 2);
		FA_aco[i]           ->Write("", 2);
	}
	for (int i = 0; i < number_phi_bins; i++) {
		FA_nominal_phi_plus[i]->Write("", 2);
	}
	if (opt == 1) FA_gen_minus_reco->Write("", 2);
	histogram_file->Close();

	TFile *ratio = new TFile(PBPB_OUTPUT_DIR + "mc_pTratio.root", "UPDATE");
	ratio->cd();
	if (opt == 1) {
		pT_spec_FA  ->Write("mc_PbPb_pT",   2);
		pT_y_spec_FA->Write("mc_PbPb_pT_y", 2);
	}
	ratio->Close();

	s->f1->Close();
}

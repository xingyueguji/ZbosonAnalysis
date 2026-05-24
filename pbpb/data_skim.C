// =============================================================================
// data_skim  (was get_data)
// =============================================================================
// Walkthrough stage 04. Reads PbPb data ntuples (OS and SS), applies the
// kinematic cuts, efficiency corrections (nominal + tnpU/D + AcoUp/Down +
// HF up/down), and writes per-centrality FA mass histograms plus
// phi-flattened versions and the per-centrality sanity-check distributions
// (pT, eta, phi, nhits, acoplanarity).
//
// Migrated from ~/ZBoson_18/get_data.C — paths now reference pbpb/paths.h,
// the cos_fit_save dependency is read from the old pp_18 folder via
// absolute path (will switch to the migrated location when pp/ lands).
//
// NOTE: vzRW / spectrumRW / tnp are instantiated but never used here (data
// doesn't get MC reweighting). Left in to keep behavior identical to the
// old macro; safe to delete in a follow-up cleanup.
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
#include "TF1.h"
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

void data_skim()
{
	TH1::SetDefaultSumw2();
	gSystem->Load(PBPB_HEADER_DIR + "libDict.so");
	gSystem->mkdir(PBPB_OUTPUT_DIR, kTRUE);

	const int number_phi_bins = 8;

	// pp_18-produced cosine fit used to flatten the phi modulation of the
	// PbPb mass peak. Reads from the old pp_18 folder until pp/ migrates.
	TFile *f_fit_function = new TFile("/Users/zhenghuang/pp_18/cos_fit_save/data.root", "READ");
	TF1 *t_PbPb_PbPb_data = (TF1 *)f_fit_function->Get("PbPb_PbPb_data");

	MC_18 *data           = new MC_18();
	MC_18 *data_same_sign = new MC_18();
	data          ->SetupRootfile(4, 0);
	data          ->SetupBranches(1);
	data_same_sign->SetupRootfile(5, 0);
	data_same_sign->SetupBranches(1);

	// Instantiated but unused — kept for parity with the old macro.
	MCReweight *vzRW = new MCReweight(
		(PBPB_WEIGHTS_DIR + "vzReweight.root").Data(),
		(PBPB_WEIGHTS_DIR + "centralityFlatteningWeight.root").Data());
	PtReweightSpectrum *spectrumRW = new PtReweightSpectrum(
		(PBPB_WEIGHTS_DIR + "ptSpectrumReweighting.root").Data());
	MuonTnP *tnp = new MuonTnP();

	TEfficiency *e[11];
	TEfficiency *e_up[11];
	TEfficiency *e_down[11];
	TEfficiency *e_acoup[11];
	TEfficiency *e_acodown[11];

	TFile *eff_f1 = new TFile(PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
	for (int i = 0; i < 11; i++) {
		e[i]         = (TEfficiency *)eff_f1->Get(Form("eff_%.1f_%.1f",         data->cenlowlimit[i], data->cenhighlimit[i]));
		e_up[i]      = (TEfficiency *)eff_f1->Get(Form("eff_U_%.1f_%.1f",       data->cenlowlimit[i], data->cenhighlimit[i]));
		e_down[i]    = (TEfficiency *)eff_f1->Get(Form("eff_D_%.1f_%.1f",       data->cenlowlimit[i], data->cenhighlimit[i]));
		e_acoup[i]   = (TEfficiency *)eff_f1->Get(Form("eff_Acoup_%.1f_%.1f",   data->cenlowlimit[i], data->cenhighlimit[i]));
		e_acodown[i] = (TEfficiency *)eff_f1->Get(Form("eff_Acodown_%.1f_%.1f", data->cenlowlimit[i], data->cenhighlimit[i]));
	}

	TH1D *FA_nominal[11], *FA_AcoUp[11], *FA_AcoDown[11], *FA_tnpU[11], *FA_tnpD[11];
	TH1D *FA_mass_range[11], *FA_HF_up[11], *FA_HF_down[11];
	TH1D *FA_nominal_phi_plus[number_phi_bins];
	TH1D *FA_nominal_phi_plus_flattened[number_phi_bins];
	TH1D *FA_inclusive_flattened = new TH1D("FA_inclusive_flattened", "", 120, 60, 120);

	// Sanity-check distributions
	TH1D *FA_n_tracks[11], *FA_pT[11], *FA_eta[11], *FA_phi[11];

	TH1D *FA_ss_nominal[11], *FA_ss_AcoUp[11], *FA_ss_AcoDown[11], *FA_ss_tnpU[11], *FA_ss_tnpD[11];
	TH1D *FA_ss_mass_range[11], *FA_ss_HF_up[11], *FA_ss_HF_down[11];

	TH1D *pT_spec_FA = new TH1D("pT_spec_FA", "", 200, 0, 200);

	double x_edges[] = {-2.4, -2.1, -1.8, -1.5, -1.2, -0.9, -0.6, -0.3,
						0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4};
	double y_edges[] = {0.0, 1.0, 3.0, 5.0, 10.0, 20.0, 40.0, 70.0, 200.0};
	int nx = sizeof(x_edges) / sizeof(double) - 1;
	int ny = sizeof(y_edges) / sizeof(double) - 1;
	TH2D *pT_y_spec_FA = new TH2D("pT_y_spec_FA", "pT vs y (variable bins)",
								   nx, x_edges, ny, y_edges);

	TH1D *FA_aco_data[11];
	TH1D *FA_no_eff_data = new TH1D("FA_nominal_inclusive_without_eff", "", 120, 60, 120);

	for (int i = 0; i < number_phi_bins; i++) {
		FA_nominal_phi_plus[i]           = new TH1D(Form("FA_nominal_phi_plus_%i", i),           "", 120, 60, 120);
		FA_nominal_phi_plus_flattened[i] = new TH1D(Form("FA_nominal_phi_plus_flattened_%i", i), "", 120, 60, 120);
	}
	for (int i = 0; i < data->centarraysize; i++) {
		FA_nominal[i]    = new TH1D(Form("FA_nominal_%i", i),    "", 120, 60, 120);
		FA_AcoUp[i]      = new TH1D(Form("FA_AcoUp_%i", i),      "", 120, 60, 120);
		FA_AcoDown[i]    = new TH1D(Form("FA_AcoDown_%i", i),    "", 120, 60, 120);
		FA_tnpU[i]       = new TH1D(Form("FA_tnpU_%i", i),       "", 120, 60, 120);
		FA_tnpD[i]       = new TH1D(Form("FA_tnpD_%i", i),       "", 120, 60, 120);
		FA_mass_range[i] = new TH1D(Form("FA_mass_range_%i", i), "", 80,  70, 110);
		FA_HF_up[i]      = new TH1D(Form("FA_HF_up_%i", i),      "", 120, 60, 120);
		FA_HF_down[i]    = new TH1D(Form("FA_HF_down_%i", i),    "", 120, 60, 120);

		FA_ss_nominal[i]    = new TH1D(Form("FA_ss_nominal_%i", i),    "", 120, 60, 120);
		FA_ss_AcoUp[i]      = new TH1D(Form("FA_ss_AcoUp_%i", i),      "", 120, 60, 120);
		FA_ss_AcoDown[i]    = new TH1D(Form("FA_ss_AcoDown_%i", i),    "", 120, 60, 120);
		FA_ss_tnpU[i]       = new TH1D(Form("FA_ss_tnpU_%i", i),       "", 120, 60, 120);
		FA_ss_tnpD[i]       = new TH1D(Form("FA_ss_tnpD_%i", i),       "", 120, 60, 120);
		FA_ss_mass_range[i] = new TH1D(Form("FA_ss_mass_range_%i", i), "", 80,  70, 110);
		FA_ss_HF_up[i]      = new TH1D(Form("FA_ss_HF_up_%i", i),      "", 120, 60, 120);
		FA_ss_HF_down[i]    = new TH1D(Form("FA_ss_HF_down_%i", i),    "", 120, 60, 120);

		FA_aco_data[i] = new TH1D(Form("FA_aco_data_%i", i), "", 100, 0, 0.1);
		FA_n_tracks[i] = new TH1D(Form("FA_n_tracks_%i", i), "", 50,  0, 50);
		FA_pT[i]       = new TH1D(Form("FA_pT_%i", i),       "", 100, 0, 100);
		FA_eta[i]      = new TH1D(Form("FA_eta_%i", i),      "", 50,  -3, +3);
		FA_phi[i]      = new TH1D(Form("FA_phi_%i", i),      "", 50,  0, 5);
	}

	int nentries = data->t1->GetEntries();
	std::cout << "We have " << nentries << " events in total" << std::endl;

	// ---- Opposite-sign loop ------------------------------------------------
	for (int i = 0; i < nentries; i++) {
		if (i % 100000 == 0) std::cout << "Event " << i << std::endl;
		data->t1->GetEntry(i);

		if (!(data->evtSel[1])) continue;
		if (!(data->evtSel[2])) continue;
		if (!(data->evtSel[3])) continue;
		if (abs(data->bestvtxZ) > 15) continue;

		int hiBin      = data->getcentrality(0);
		int hiBin_UP   = data->getcentrality(1);
		int hiBin_DOWN = data->getcentrality(2);

		if (!(data->trigHLT[6])) continue;

		for (int j = 0; j < data->candSize; j++) {
			if (data->mass[j] < data->masslowlimit || data->mass[j] > data->masshighlimit) continue;
			if (data->pTD1[j] < data->ptlowlimit) continue;
			if (data->pTD2[j] < data->ptlowlimit) continue;
			if (abs(data->EtaD1[j]) > 2.4) continue;
			if (abs(data->EtaD2[j]) > 2.4) continue;
			if (data->VtxProb[j] < 0.001) continue;
			if (abs(data->y[j]) > 2.4) continue;
			if (!(data->tightMuon1Cut(j, "POG") && data->tightMuon2Cut(j, "POG"))) continue;

			bool isDaughter1Trigger = data->trigMuon1->at(6).at(j);
			bool isDaughter2Trigger = data->trigMuon2->at(6).at(j);
			if (!(isDaughter1Trigger || isDaughter2Trigger)) continue;

			if (data->chargeD1[j] == data->chargeD2[j]) continue;  // OS only

			int centbinpositioncounter[11]      = {};
			int centbinpositioncounter_UP[11]   = {};
			int centbinpositioncounter_DOWN[11] = {};
			data->CentBinSearching(centbinpositioncounter,      hiBin);
			data->CentBinSearching(centbinpositioncounter_UP,   hiBin_UP);
			data->CentBinSearching(centbinpositioncounter_DOWN, hiBin_DOWN);

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(data->PhiD1[j] - data->PhiD2[j]))) / TMath::Pi();
			bool passesAco[3] = {1, 1, 1};
			if (data->pT[j] < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
			if (data->pT[j] < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
			if (data->pT[j] < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

			if (passesAco[0]) {
				double efficiency = data->getEfficiency(e[10], data->y[j], data->pT[j]);
				pT_spec_FA  ->Fill(data->pT[j],          1.0 / efficiency);
				pT_y_spec_FA->Fill(data->y[j], data->pT[j], 1.0 / efficiency);

				Int_t phibin = data->GetPhiBin(data->PhiD1[j], number_phi_bins);

				double A = t_PbPb_PbPb_data->GetParameter(0);  // cosine constant term
				const double mass_corr = data->mass[j] - t_PbPb_PbPb_data->Eval(data->PhiD1[j]) + A;

				FA_nominal_phi_plus_flattened[phibin]->Fill(mass_corr,    1.0 / efficiency);
				FA_inclusive_flattened              ->Fill(mass_corr,    1.0 / efficiency);
				FA_nominal_phi_plus[phibin]         ->Fill(data->mass[j], 1.0 / efficiency);
				FA_no_eff_data                      ->Fill(data->mass[j], 1.0);
			}

			for (int k = 0; k < data->centarraysize; k++) {
				if (centbinpositioncounter[k] != 0) {
					double efficiency      = data->getEfficiency(e[k],      data->y[j], data->pT[j]);
					double efficiency_up   = data->getEfficiency(e_up[k],   data->y[j], data->pT[j]);
					double efficiency_down = data->getEfficiency(e_down[k], data->y[j], data->pT[j]);

					FA_aco_data[k]->Fill(acoplanarity);

					if (passesAco[0]) {
						FA_nominal[k]   ->Fill(data->mass[j], 1.0 / efficiency);
						FA_tnpU[k]      ->Fill(data->mass[j], 1.0 / efficiency_up);
						FA_tnpD[k]      ->Fill(data->mass[j], 1.0 / efficiency_down);
						FA_mass_range[k]->Fill(data->mass[j], 1.0 / efficiency);
						FA_n_tracks[k]  ->Fill(data->NHitD1[j], 1.0 / efficiency);
						FA_n_tracks[k]  ->Fill(data->NHitD2[j], 1.0 / efficiency);
						FA_pT[k]        ->Fill(data->pTD1[j],   1.0 / efficiency);
						FA_pT[k]        ->Fill(data->pTD2[j],   1.0 / efficiency);
						FA_eta[k]       ->Fill(data->EtaD1[j],  1.0 / efficiency);
						FA_eta[k]       ->Fill(data->EtaD2[j],  1.0 / efficiency);
						FA_phi[k]       ->Fill(data->PhiD1[j],  1.0 / efficiency);
						FA_phi[k]       ->Fill(data->PhiD2[j],  1.0 / efficiency);
					}
					if (passesAco[1]) {
						double efficiency_acoup = data->getEfficiency(e_acoup[k], data->y[j], data->pT[j]);
						FA_AcoUp[k]->Fill(data->mass[j], 1.0 / efficiency_acoup);
					}
					if (passesAco[2]) {
						double efficiency_acodown = data->getEfficiency(e_acodown[k], data->y[j], data->pT[j]);
						FA_AcoDown[k]->Fill(data->mass[j], 1.0 / efficiency_acodown);
					}
				}
				if (centbinpositioncounter_UP[k] != 0 && passesAco[0]) {
					double efficiency = data->getEfficiency(e[k], data->y[j], data->pT[j]);
					FA_HF_up[k]->Fill(data->mass[j], 1.0 / efficiency);
				}
				if (centbinpositioncounter_DOWN[k] != 0 && passesAco[0]) {
					double efficiency = data->getEfficiency(e[k], data->y[j], data->pT[j]);
					FA_HF_down[k]->Fill(data->mass[j], 1.0 / efficiency);
				}
			}
		}
	}

	// ---- Same-sign loop ----------------------------------------------------
	for (int i = 0; i < data_same_sign->t1->GetEntries(); i++) {
		if (i % 100000 == 0) std::cout << "Event " << i << std::endl;
		data_same_sign->t1->GetEntry(i);

		if (!(data_same_sign->evtSel[1])) continue;
		if (!(data_same_sign->evtSel[2])) continue;
		if (!(data_same_sign->evtSel[3])) continue;
		if (abs(data_same_sign->bestvtxZ) > 15) continue;

		int hiBin      = data_same_sign->getcentrality(0);
		int hiBin_UP   = data_same_sign->getcentrality(1);
		int hiBin_DOWN = data_same_sign->getcentrality(2);

		int centbinpositioncounter[11]      = {};
		int centbinpositioncounter_UP[11]   = {};
		int centbinpositioncounter_DOWN[11] = {};
		data_same_sign->CentBinSearching(centbinpositioncounter,      hiBin);
		data_same_sign->CentBinSearching(centbinpositioncounter_UP,   hiBin_UP);
		data_same_sign->CentBinSearching(centbinpositioncounter_DOWN, hiBin_DOWN);

		if (!(data_same_sign->trigHLT[6])) continue;

		for (int j = 0; j < data_same_sign->candSize; j++) {
			if (data_same_sign->mass[j] < data_same_sign->masslowlimit || data_same_sign->mass[j] > data_same_sign->masshighlimit) continue;
			if (data_same_sign->pTD1[j] < data_same_sign->ptlowlimit) continue;
			if (data_same_sign->pTD2[j] < data_same_sign->ptlowlimit) continue;
			if (abs(data_same_sign->EtaD1[j]) > 2.4) continue;
			if (abs(data_same_sign->EtaD2[j]) > 2.4) continue;
			if (data_same_sign->VtxProb[j] < 0.001) continue;
			if (abs(data_same_sign->y[j]) > 2.4) continue;
			if (!(data_same_sign->tightMuon1Cut(j, "POG") && data_same_sign->tightMuon2Cut(j, "POG"))) continue;

			bool isDaughter1Trigger = data_same_sign->trigMuon1->at(6).at(j);
			bool isDaughter2Trigger = data_same_sign->trigMuon2->at(6).at(j);
			if (!(isDaughter1Trigger || isDaughter2Trigger)) continue;

			if (data_same_sign->chargeD1[j] != data_same_sign->chargeD2[j]) continue;  // SS only

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(data_same_sign->PhiD1[j] - data_same_sign->PhiD2[j]))) / TMath::Pi();
			bool passesAco[3] = {1, 1, 1};
			if (data_same_sign->pT[j] < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
			if (data_same_sign->pT[j] < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
			if (data_same_sign->pT[j] < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

			for (int k = 0; k < data_same_sign->centarraysize; k++) {
				if (centbinpositioncounter[k] != 0) {
					double efficiency      = data_same_sign->getEfficiency(e[k],      data_same_sign->y[j], data_same_sign->pT[j]);
					double efficiency_up   = data_same_sign->getEfficiency(e_up[k],   data_same_sign->y[j], data_same_sign->pT[j]);
					double efficiency_down = data_same_sign->getEfficiency(e_down[k], data_same_sign->y[j], data_same_sign->pT[j]);

					if (passesAco[0]) {
						FA_ss_nominal[k]   ->Fill(data_same_sign->mass[j], 1.0 / efficiency);
						FA_ss_tnpU[k]      ->Fill(data_same_sign->mass[j], 1.0 / efficiency_up);
						FA_ss_tnpD[k]      ->Fill(data_same_sign->mass[j], 1.0 / efficiency_down);
						FA_ss_mass_range[k]->Fill(data_same_sign->mass[j], 1.0 / efficiency);
					}
					if (passesAco[1]) {
						double efficiency_acoup = data_same_sign->getEfficiency(e_acoup[k], data_same_sign->y[j], data_same_sign->pT[j]);
						FA_ss_AcoUp[k]->Fill(data_same_sign->mass[j], 1.0 / efficiency_acoup);
					}
					if (passesAco[2]) {
						double efficiency_acodown = data_same_sign->getEfficiency(e_acodown[k], data_same_sign->y[j], data_same_sign->pT[j]);
						FA_ss_AcoDown[k]->Fill(data_same_sign->mass[j], 1.0 / efficiency_acodown);
					}
				}
				if (centbinpositioncounter_UP[k] != 0) {
					double efficiency = data_same_sign->getEfficiency(e[k], data_same_sign->y[j], data_same_sign->pT[j]);
					FA_ss_HF_up[k]->Fill(data_same_sign->mass[j], 1.0 / efficiency);
				}
				if (centbinpositioncounter_DOWN[k] != 0) {
					double efficiency = data_same_sign->getEfficiency(e[k], data_same_sign->y[j], data_same_sign->pT[j]);
					FA_ss_HF_down[k]->Fill(data_same_sign->mass[j], 1.0 / efficiency);
				}
			}
		}
	}

	TFile *histogram_file = new TFile(PBPB_OUTPUT_DIR + "data_file.root", "UPDATE");
	histogram_file->cd();
	for (int i = 0; i < data->centarraysize; i++) {
		FA_nominal[i]      ->Write("", 2);
		FA_AcoUp[i]        ->Write("", 2);
		FA_AcoDown[i]      ->Write("", 2);
		FA_tnpU[i]         ->Write("", 2);
		FA_tnpD[i]         ->Write("", 2);
		FA_mass_range[i]   ->Write("", 2);
		FA_HF_up[i]        ->Write("", 2);
		FA_HF_down[i]      ->Write("", 2);

		FA_ss_nominal[i]   ->Write("", 2);
		FA_ss_AcoUp[i]     ->Write("", 2);
		FA_ss_AcoDown[i]   ->Write("", 2);
		FA_ss_tnpU[i]      ->Write("", 2);
		FA_ss_tnpD[i]      ->Write("", 2);
		FA_ss_mass_range[i]->Write("", 2);
		FA_ss_HF_up[i]     ->Write("", 2);
		FA_ss_HF_down[i]   ->Write("", 2);

		FA_aco_data[i]     ->Write("", 2);
		FA_n_tracks[i]     ->Write("", 2);
		FA_pT[i]           ->Write("", 2);
		FA_eta[i]          ->Write("", 2);
		FA_phi[i]          ->Write("", 2);
	}
	for (int i = 0; i < number_phi_bins; i++) {
		FA_nominal_phi_plus[i]          ->Write("", TObject::kOverwrite);
		FA_nominal_phi_plus_flattened[i]->Write("", TObject::kOverwrite);
	}
	FA_no_eff_data        ->Write("", 2);
	FA_inclusive_flattened->Write("", TObject::kOverwrite);
	histogram_file->Close();

	TFile *pT_file = new TFile(PBPB_OUTPUT_DIR + "pT_file.root", "UPDATE");
	pT_file->cd();
	pT_spec_FA  ->Write("", 2);
	pT_y_spec_FA->Write("", 2);

	data->f1->Close();
}

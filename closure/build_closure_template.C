// =============================================================================
// build_closure_template — STANDALONE CLOSURE STUDY (not part of the pipeline)
// =============================================================================
// Builds the centrality-INCLUSIVE (0-100%, slot 4) PbPb template grid used by
// both closure fits, deformed by the zero-centered 41x41 ratio grid from
// make_closure_ratio.C (5 MeV steps, (0,0) = grid point (20,20)).
//
// The MC event loop is a faithful copy of pbpb/templates.C's nominal
// version-2 fill (same copy pbpb/build_noeff_template.C uses), restricted to
// centrality bin 4: fill weight = eventweight * r / efficiency with
//   r          = ratio TF1 evaluated at the post-FSR gen Z mass
//                (MC_18::Calc_Z_gen — rebuilt from the two gen daughter
//                muons) for gen-matched candidates, reco mass otherwise;
//   efficiency = eff_noSF_0.0_100.0 from mc_eff.root;
//   eventweight= vz/centrality reweight x Ncoll x LHE x Z-pT spectrum.
//
// Output: output/closure/template_PbPb_closure.root
//         keys template_FA_nominal_{shift}_{smear}_4, shift/smear in 0..40
// Run:    cd closure && root -b -q -l 'build_closure_template.C+'
//         (needs output/closure/ratio_zero_centered.root first)
// =============================================================================

#include "../pbpb/MC_18.h"
#include "../pbpb/MuonTnP.h"
#include "../pbpb/MCReweight.h"
#include "../pbpb/ptReweightSpectrum.h"
#include "../pbpb/paths.h"
#include "paths.h"

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TMath.h"
#include "TEfficiency.h"
#include "TSystem.h"
#include "TString.h"

#include <iostream>
#include <chrono>

void build_closure_template(int version = 2)
{
	auto start = std::chrono::high_resolution_clock::now();
	TH1::SetDefaultSumw2();
	TH1::AddDirectory(kFALSE);

	const int nbins_mass_shift = 41;   // closure grid (5 MeV steps), NOT the pipeline's 42
	const int nbins_smear      = 41;
	const int kCent            = 4;    // centrality bin 4 = 0-100% (inclusive)

	MC_18 *s = new MC_18();

	// --- Zero-centered ratio grid from make_closure_ratio.C --------------------
	const TString ratio_path = CLOSURE_OUTPUT_DIR + "ratio_zero_centered.root";
	if (gSystem->AccessPathName(ratio_path, kFileExists) != 0) {
		std::cerr << "ERROR: ratio file not found: " << ratio_path
		          << "\n       run make_closure_ratio.C first\n";
		return;
	}
	TFile *ratio_file = new TFile(ratio_path, "READ");

	// --- Allocate the template grid, cent 4 only -------------------------------
	TF1  *t_ratio[nbins_mass_shift][nbins_smear];
	TH1D *tmpl[nbins_mass_shift][nbins_smear];
	for (int i = 0; i < nbins_mass_shift; ++i) {
		for (int j = 0; j < nbins_smear; ++j) {
			t_ratio[i][j] = (TF1 *)ratio_file->Get(Form("Compare_shift_%i_smear_%i", i, j));
			// Same key naming as the nominal template build (template_FA_nominal_{i}_{j}_4)
			// so the fit script reads it with the familiar pattern.
			tmpl[i][j] = new TH1D(Form("template_FA_nominal_%i_%i_%i", i, j, kCent), "", 120, 60, 120);
			tmpl[i][j]->SetDirectory(0);
			if (!t_ratio[i][j]) {
				std::cerr << "ERROR: missing ratio TF1 Compare_shift_" << i
				          << "_smear_" << j << " in " << ratio_path << "\n";
				return;
			}
		}
	}

	// --- MC reader + weights + efficiency (verbatim from templates.C) -----------
	gSystem->Load(PBPB_HEADER_DIR + "libDict.so");

	MCReweight *vzRW = new MCReweight(
		(PBPB_WEIGHTS_DIR + "vzReweight.root").Data(),
		(PBPB_WEIGHTS_DIR + "centralityFlatteningWeight.root").Data());
	PtReweightSpectrum *spectrumRW = new PtReweightSpectrum(
		(PBPB_WEIGHTS_DIR + "ptSpectrumReweighting.root").Data());

	s->SetupRootfile(1, 1);
	s->SetupBranches(0);

	TFile *eff_f1 = new TFile(PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
	TEfficiency *e4 = (TEfficiency *)eff_f1->Get(
		Form("eff_noSF_%.1f_%.1f", s->cenlowlimit[kCent], s->cenhighlimit[kCent]));
	if (!e4) {
		std::cerr << "ERROR: missing TEfficiency eff_noSF_"
		          << Form("%.1f_%.1f", s->cenlowlimit[kCent], s->cenhighlimit[kCent])
		          << " in mc_eff.root\n";
		return;
	}

	Long64_t totalEntries = s->t1->GetEntries();
	std::cout << "entries is " << totalEntries << std::endl;

	// --- Main MC event loop (mirrors templates.C, nominal + cent-4 path) --------
	for (Long64_t i = 0; i < totalEntries; i++) {
		if (i % 5000 == 0) {
			auto now = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = now - start;
			double remaining = elapsed.count() * (totalEntries - i) / (i + 1);
			std::cout << "Progress: " << (100.0 * i / totalEntries) << "%  ETA "
			          << static_cast<int>(remaining) << "s\r" << std::flush;
		}

		s->t1->GetEntry(i);

		if (!(s->evtSel[1])) continue;
		if (!(s->evtSel[2])) continue;
		if (!(s->evtSel[3])) continue;
		if (abs(s->bestvtxZ) > 15) continue;

		int hiBin = s->getcentrality(3);
		float eventweight = vzRW->reweightFactor(s->bestvtxZ) * vzRW->reweightFactorCent(hiBin)
		                  * s->Ncoll[hiBin] * (s->weightLHE_gen->at(1080) / 10000.0);

		if (!(s->trigHLT[6])) continue;

		bool isTau = false;
		for (unsigned int j = 0; j < s->candSize_gen; j++) {
			if (TMath::Abs(s->DecayID_gen[j]) == 23) {
				eventweight *= spectrumRW->getReweightFactorMuon(s->pT_gen[j]);
				isTau = false;
				break;
			}
			if (TMath::Abs(s->DecayID_gen[j]) == 15) {
				isTau = true;
				break;
			}
		}

		for (unsigned int j = 0; j < s->candSize; j++) {
			if (s->mass[j] < s->masslowlimit || s->mass[j] > s->masshighlimit) continue;
			if (s->pTD1[j] < s->ptlowlimit) continue;
			if (s->pTD2[j] < s->ptlowlimit) continue;
			if (abs(s->EtaD1[j]) > 2.4) continue;
			if (abs(s->EtaD2[j]) > 2.4) continue;
			if (s->VtxProb[j] < 0.001) continue;
			if (abs(s->y[j]) > 2.4) continue;
			if (!(s->tightMuon1Cut(j, "POG") && s->tightMuon2Cut(j, "POG"))) continue;

			bool isDaughter1Trigger = s->trigMuon1->at(6).at(j);
			bool isDaughter2Trigger = s->trigMuon2->at(6).at(j);
			if (!(isDaughter1Trigger || isDaughter2Trigger)) continue;
			if (s->chargeD1[j] == s->chargeD2[j]) continue;  // OS only
			if (isTau) continue;

			int centbinpositioncounter[11] = {};
			s->CentBinSearching(centbinpositioncounter, hiBin);
			if (centbinpositioncounter[kCent] == 0) continue;  // every 0-100% event passes

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(s->PhiD1[j] - s->PhiD2[j]))) / TMath::Pi();
			bool passesAco0 = !(s->pT[j] < 1.25 && acoplanarity < 0.001);
			if (!passesAco0) continue;

			// gen-level match (for version-2 eval_at), same as templates.C
			bool isgenmatching   = false;
			int  matchedgenindex = -1;
			for (unsigned int gen_index = 0; gen_index < s->candSize_gen; gen_index++) {
				if (s->RecIdx_gen[gen_index] == (int)j) {
					isgenmatching   = true;
					matchedgenindex = gen_index;
					break;
				}
			}
			if (!isgenmatching && version == 0) continue;

			double efficiency = s->getEfficiency(e4, s->y[j], s->pT[j]);
			double eval_at    = isgenmatching ? s->Calc_Z_gen(matchedgenindex) : s->mass[j];

			for (int ms = 0; ms < nbins_mass_shift; ms++) {
				for (int sm = 0; sm < nbins_smear; sm++) {
					double r = t_ratio[ms][sm]->Eval(eval_at);
					// version-2 semantics: ratio weight applied to all entries.
					double rfac = (isgenmatching || version == 2) ? r : 1.0;
					tmpl[ms][sm]->Fill(s->mass[j], eventweight * rfac / efficiency);
				}
			}
		}
	}
	std::cout << std::endl;

	// --- Write the template file -------------------------------------------------
	gSystem->mkdir(CLOSURE_OUTPUT_DIR, kTRUE);
	const TString out_path = CLOSURE_OUTPUT_DIR + "template_PbPb_closure.root";

	TFile *f_out = new TFile(out_path, "RECREATE");
	f_out->cd();
	for (int i = 0; i < nbins_mass_shift; ++i)
		for (int j = 0; j < nbins_smear; ++j)
			tmpl[i][j]->Write();
	f_out->Close();

	std::cout << "Wrote " << out_path << std::endl;
	std::cout << "Done." << std::endl;
}

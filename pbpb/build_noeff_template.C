// =============================================================================
// build_noeff_template  —  STANDALONE CROSS-CHECK (not part of the pipeline)
// =============================================================================
// Purpose
// -------
// One-off check: does removing the per-muon efficiency correction shift the
// extracted Z mass / width in the 0-100% centrality bin?
//
// This macro runs ONE MC event loop (a faithful copy of pbpb/templates.C's
// nominal, version-2 fill, restricted to centrality bin 4 = 0-100%) and fills
// TWO template grids that differ ONLY by the 1/efficiency factor:
//
//   template_PbPb_eff_check.root    template_FA_nominal_{shift}_{smear}_4
//                                   filled with eventweight * r / efficiency
//                                   (reproduces the nominal template build)
//
//   template_PbPb_noeff_check.root  template_FA_nominal_{shift}_{smear}_4
//                                   filled with eventweight * r
//                                   (efficiency correction dropped)
//
// EVERYTHING ELSE IS IDENTICAL between the two: the 2D pT-reweight ratio r,
// the vz / centrality / Ncoll / LHE event weights, the pT-spectrum reweight,
// gen-matching, and all kinematic cuts. So any difference the downstream χ²
// scan finds between the two is carried by the efficiency correction alone.
//
// Because both grids come out of the SAME loop, the comparison is internally
// controlled — it does not depend on the (coarse-vs-fine) details of how the
// production nominal result was extracted.
//
// Only centrality bin 4 (0-100%, cenlowlimit[4]=0, cenhighlimit[4]=100) is
// built; that is the only bin the cross-check fits. The downstream driver
// (pp/run_noeff_check.C) reads only the cent-4 keys.
//
// Run:  cd pbpb && root -b -q -l 'build_noeff_template.C'
// =============================================================================

#include "MC_18.h"
#include "MuonTnP.h"
#include "MCReweight.h"
#include "ptReweightSpectrum.h"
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

void build_noeff_template(int version = 2)
{
	auto start = std::chrono::high_resolution_clock::now();
	TH1::SetDefaultSumw2();
	TH1::AddDirectory(kFALSE);  // don't auto-attach new histos to gDirectory
	                            // (the two grids share names; we route each to
	                            //  its own file explicitly via f->cd()).

	const int nbins_mass_shift = 42;
	const int nbins_smear      = 42;
	const int kCent            = 4;  // centrality bin 4 = 0-100% (the only bin we fit)

	MC_18 *s = new MC_18();

	// --- Coarse basis ratio grid for cent 4 (same input as templates.C "PbPb") ---
	const TString ratio_path = Form("/Users/zhenghuang/bwgaus/raw_%.1f_%.1f.root",
	                                s->cenlowlimit[kCent], s->cenhighlimit[kCent]);
	if (gSystem->AccessPathName(ratio_path, kFileExists) != 0) {
		std::cerr << "ERROR: ratio file not found: " << ratio_path << "\n";
		return;
	}
	TFile *ratio_file = new TFile(ratio_path, "READ");

	// --- Allocate the two template grids (eff + noeff), cent 4 only -------------
	TF1  *t_ratio[nbins_mass_shift][nbins_smear];
	TH1D *tmpl_eff[nbins_mass_shift][nbins_smear];
	TH1D *tmpl_noeff[nbins_mass_shift][nbins_smear];
	for (int i = 0; i < nbins_mass_shift; ++i) {
		for (int j = 0; j < nbins_smear; ++j) {
			t_ratio[i][j]    = (TF1 *)ratio_file->Get(Form("Compare_shift_%i_smear_%i", i, j));
			// Key names match the nominal template build so the χ² engine reads
			// them with no changes (it asks for template_FA_nominal_{i}_{j}_4).
			// Both grids share the same name, so detach from any file directory
			// (SetDirectory(0)) and write each into its own file via f->cd().
			tmpl_eff[i][j]   = new TH1D(Form("template_FA_nominal_%i_%i_%i", i, j, kCent), "", 120, 60, 120);
			tmpl_noeff[i][j] = new TH1D(Form("template_FA_nominal_%i_%i_%i", i, j, kCent), "", 120, 60, 120);
			tmpl_eff[i][j]  ->SetDirectory(0);
			tmpl_noeff[i][j]->SetDirectory(0);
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

	// nominal efficiency for cent 4 (eff_noSF, exactly as templates.C uses).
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
					// The ONLY difference between the two grids:
					tmpl_eff[ms][sm]  ->Fill(s->mass[j], eventweight * rfac / efficiency);
					tmpl_noeff[ms][sm]->Fill(s->mass[j], eventweight * rfac);
				}
			}
		}
	}
	std::cout << std::endl;

	// --- Write the two template files -------------------------------------------
	const TString out_dir = PBPB_OUTPUT_DIR + Form("version_%d/", version);
	gSystem->mkdir(out_dir, kTRUE);

	const TString eff_path   = out_dir + "template_PbPb_eff_check.root";
	const TString noeff_path = out_dir + "template_PbPb_noeff_check.root";

	TFile *f_eff = new TFile(eff_path, "RECREATE");
	f_eff->cd();
	for (int i = 0; i < nbins_mass_shift; ++i)
		for (int j = 0; j < nbins_smear; ++j)
			tmpl_eff[i][j]->Write();
	f_eff->Close();

	TFile *f_noeff = new TFile(noeff_path, "RECREATE");
	f_noeff->cd();
	for (int i = 0; i < nbins_mass_shift; ++i)
		for (int j = 0; j < nbins_smear; ++j)
			tmpl_noeff[i][j]->Write();
	f_noeff->Close();

	std::cout << "Wrote " << eff_path   << std::endl;
	std::cout << "Wrote " << noeff_path << std::endl;
	std::cout << "Done." << std::endl;
}

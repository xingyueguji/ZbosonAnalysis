// =============================================================================
// templates  (was get_all_bk_mc_template)
// =============================================================================
// Walkthrough stage 06. Master template factory.
//
// For one PbPb-or-pp "variant" (e.g. "PbPb_zoomin_nominal", "pp_zoomin_tnpU",
// "PbPb_pp_mc_special") and one fill-method "version" (0=legacy, 1=direct,
// 2=with modification — version 2 is canonical), produces the 4 grids of
// per-centrality templates and writes them to one ROOT file:
//
//   template_FA_nominal_{shift}_{smear}_{cent}
//   template_FA_acoup_{shift}_{smear}_{cent}
//   template_FA_acodown_{shift}_{smear}_{cent}
//   template_FA_mass_range_{shift}_{smear}_{cent}
//
// plus the per-centrality template_FA_nominal_vaccum_{cent}.
//
// Variants are listed in the VARIANTS table below — adding a new one is one
// row. The walkthrough loops over the canonical PbPb + pp set; you can also
// call templates("<name>") directly for ad-hoc work.
//
// Migrated from ~/ZBoson_18/get_all_bk_mc_template.C, which had:
//   - A 26-way `int type` switch for input paths
//   - A 3 × 26 (version × type) switch for output filenames
//   - No presence-check on input files (caused chisquaretest.h to crash
//     when a new systematic was added without the matching ratio file)
//
// This version replaces both switches with a single table and adds the
// presence check. Same on-disk outputs.
//
// PATHS:
//   - Zoomin inputs (PbPb_zoomin_*, pp_zoomin_*) read from the migrated
//     ratios/ output dir: /Users/zhenghuang/Zanalysis/output/ratios/.
//   - Non-zoomin (PbPb, pp_bk, pp_nobk, pp_mass_range) and specials
//     (PbPb_pp_*) read from the untouched old folder /Users/zhenghuang/bwgaus/
//     until they're either migrated or confirmed dead.
//   - Outputs land under /Users/zhenghuang/Zanalysis/output/pbpb/rootfile/version_X/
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

namespace {

// One entry per variant.
//   name           — matches the output filename: template_<name>.root
//   input_path     — printf-format path. %s = "version_0|1|2", %.1f_%.1f = cent
//   per_centrality — true: open 11 files (one per centrality bin);
//                    false: open one file and reuse for all 11 bins
struct Variant {
	const char *name;
	const char *input_path;
	bool        per_centrality;
};

const Variant VARIANTS[] = {
	// ----- non-zoomin (coarse) — old bwgaus/, untouched ----------------------
	{"PbPb",                         "/Users/zhenghuang/bwgaus/raw_%.1f_%.1f.root",                                  true},
	{"pp_bk",                        "/Users/zhenghuang/bwgaus/pp_raw_bk.root",                                      false},
	{"pp_nobk",                      "/Users/zhenghuang/bwgaus/pp_raw_nobk.root",                                    false},
	{"pp_mass_range",                "/Users/zhenghuang/bwgaus/pp_raw_mass_range.root",                              false},

	// ----- PbPb zoomin — new ratios/ output ----------------------------------
	{"PbPb_zoomin_nominal",          "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_nominal_%.1f_%.1f.root",            true},
	{"PbPb_zoomin_tnpU",             "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_tnpU_%.1f_%.1f.root",               true},
	{"PbPb_zoomin_tnpD",             "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_tnpD_%.1f_%.1f.root",               true},
	{"PbPb_zoomin_acoup",            "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_acoup_%.1f_%.1f.root",              true},
	{"PbPb_zoomin_acodown",          "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_acodown_%.1f_%.1f.root",            true},
	{"PbPb_zoomin_nominal_no_bksub", "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_nominal_no_bk_sub_%.1f_%.1f.root",  true},
	{"PbPb_zoomin_nominal_range",    "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_nominal_range_%.1f_%.1f.root",      true},
	{"PbPb_zoomin_HF_up",            "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_HF_up_%.1f_%.1f.root",              true},
	{"PbPb_zoomin_HF_down",          "/Users/zhenghuang/Zanalysis/output/ratios/zoomin/%s/PbPb_FA_HF_down_%.1f_%.1f.root",            true},

	// ----- pp zoomin — new ratios/ output ------------------------------------
	{"pp_zoomin_nominal",            "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_nominal_22.root",             false},
	{"pp_zoomin_tnpU",               "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_tnpU_22.root",                false},
	{"pp_zoomin_tnpD",               "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_tnpD_22.root",                false},
	{"pp_zoomin_acoup",              "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_acoup_22.root",               false},
	{"pp_zoomin_acodown",            "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_acodown_22.root",             false},
	{"pp_zoomin_nominal_no_bksub",   "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_nominal_no_bk_sub_22.root",   false},
	{"pp_zoomin_nominal_range",      "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_nominal_range_22.root",       false},
	{"pp_zoomin_nominal_1D_pT",      "/Users/zhenghuang/Zanalysis/output/ratios/zoomin_pp/%s/pp_FA_1D_pT_22.root",               false},

	// ----- specials (PbPb-vs-pp MC comparison, phi-fit) — old bwgaus/ -------
	{"PbPb_pp_mc_special",           "/Users/zhenghuang/bwgaus/PbPb_pp_mc_special.root",                            false},
	{"PbPb_pp_mc_special_zoomin",    "/Users/zhenghuang/bwgaus/PbPb_pp_mc_special_zoom_in.root",                    false},
	{"PbPb_pp_mc_phi",               "/Users/zhenghuang/bwgaus/PbPb_pp_mc_special_-0.04_0.06_-0.04_0.04.root",      false},
	{"PbPb_pp_data_phi_PbPb",        "/Users/zhenghuang/bwgaus/PbPb_pp_data_special_-0.5_0.0_-0.3_0.4.root",        false},
	{"PbPb_pp_data_phi_pp",          "/Users/zhenghuang/bwgaus/PbPb_pp_data_special_-0.3_0.1_0.0_0.2.root",         false},
};
const int NUM_VARIANTS = sizeof(VARIANTS) / sizeof(Variant);

const Variant *find_variant(const TString &name)
{
	for (int i = 0; i < NUM_VARIANTS; ++i)
		if (name == VARIANTS[i].name) return &VARIANTS[i];
	return nullptr;
}

// Returns true iff the file at `path` exists and is openable as a TFile.
bool file_exists(const TString &path)
{
	if (gSystem->AccessPathName(path, kFileExists) != 0) return false;
	return true;
}

}  // namespace

void templates(TString variant_name = "PbPb_zoomin_nominal", int version = 2)
{
	auto start = std::chrono::high_resolution_clock::now();
	TH1::SetDefaultSumw2();

	const Variant *v = find_variant(variant_name);
	if (!v) {
		std::cerr << "ERROR: unknown variant '" << variant_name
		          << "'. Known variants:\n";
		for (int i = 0; i < NUM_VARIANTS; ++i)
			std::cerr << "  " << VARIANTS[i].name << "\n";
		return;
	}
	if (version < 0 || version > 2) {
		std::cerr << "ERROR: version must be 0, 1, or 2 (got " << version << ")\n";
		return;
	}

	std::cout << "Variant: " << v->name << "  version: " << version
	          << "  per_centrality: " << (v->per_centrality ? "yes" : "no") << std::endl;

	const TString versionname = Form("version_%d", version);

	const int nbins_mass_shift = 42;
	const int nbins_smear      = 42;
	const int nbins_cent       = 11;

	MC_18 *s = new MC_18();

	// -- Open input ratio files (with presence check) -------------------------
	TFile *ratio_file_raw[nbins_cent] = {nullptr};
	for (int i = 0; i < nbins_cent; i++) {
		TString path;
		if (v->per_centrality) {
			// Format string has two %.1f slots (cent low/high) and possibly %s
			// for the version subdir.
			if (TString(v->input_path).Contains("%s")) {
				path = Form(v->input_path, versionname.Data(),
				            s->cenlowlimit[i], s->cenhighlimit[i]);
			} else {
				path = Form(v->input_path, s->cenlowlimit[i], s->cenhighlimit[i]);
			}
		} else {
			// Single file reused for every centrality bin
			if (TString(v->input_path).Contains("%s")) {
				path = Form(v->input_path, versionname.Data());
			} else {
				path = v->input_path;
			}
		}

		if (!file_exists(path)) {
			std::cerr << "ERROR: input ratio file not found for variant '"
			          << v->name << "' cent " << i << ":\n"
			          << "       " << path << "\n"
			          << "       Did you run the ratios stage (walkthrough 11/12)?\n";
			return;
		}
		ratio_file_raw[i] = new TFile(path, "READ");
	}

	// -- Set up output (variant + version → single ROOT file) ----------------
	const TString output_dir = PBPB_OUTPUT_DIR + versionname + "/";
	gSystem->mkdir(output_dir, kTRUE);
	const TString output_path = output_dir + "template_" + variant_name + ".root";

	// -- Allocate the four template grids + the vaccum slot ------------------
	const TString ratio_name_fmt = "Compare_shift_%i_smear_%i";
	TF1   *t_ratio_raw[nbins_mass_shift][nbins_smear][nbins_cent];
	TH1D  *template_FA_nominal[nbins_mass_shift][nbins_smear][nbins_cent];
	TH1D  *template_FA_acoup[nbins_mass_shift][nbins_smear][nbins_cent];
	TH1D  *template_FA_acodown[nbins_mass_shift][nbins_smear][nbins_cent];
	TH1D  *template_FA_mass_range[nbins_mass_shift][nbins_smear][nbins_cent];
	TH1D  *template_FA_nominal_vaccum[nbins_cent];

	for (int i = 0; i < nbins_mass_shift; ++i) {
		for (int j = 0; j < nbins_smear; ++j) {
			for (int k = 0; k < nbins_cent; ++k) {
				t_ratio_raw[i][j][k]            = (TF1 *)ratio_file_raw[k]->Get(Form(ratio_name_fmt, i, j));
				template_FA_nominal[i][j][k]    = new TH1D(Form("template_FA_nominal_%i_%i_%i",    i, j, k), "", 120, 60, 120);
				template_FA_acoup[i][j][k]      = new TH1D(Form("template_FA_acoup_%i_%i_%i",      i, j, k), "", 120, 60, 120);
				template_FA_acodown[i][j][k]    = new TH1D(Form("template_FA_acodown_%i_%i_%i",    i, j, k), "", 120, 60, 120);
				template_FA_mass_range[i][j][k] = new TH1D(Form("template_FA_mass_range_%i_%i_%i", i, j, k), "", 80,  70, 110);
			}
		}
	}
	for (int i = 0; i < nbins_cent; ++i) {
		template_FA_nominal_vaccum[i] = new TH1D(Form("template_FA_nominal_vaccum_%i", i), "", 120, 60, 120);
	}

	// -- Variant-independent: set up MC reader + weights + efficiency --------
	gSystem->Load(PBPB_HEADER_DIR + "libDict.so");

	MCReweight *vzRW = new MCReweight(
		(PBPB_WEIGHTS_DIR + "vzReweight.root").Data(),
		(PBPB_WEIGHTS_DIR + "centralityFlatteningWeight.root").Data());
	PtReweightSpectrum *spectrumRW = new PtReweightSpectrum(
		(PBPB_WEIGHTS_DIR + "ptSpectrumReweighting.root").Data());
	MuonTnP *tnp = new MuonTnP();

	s->SetupRootfile(1, 1);
	s->SetupBranches(0);

	TEfficiency *e[11], *e_acoup[11], *e_acodown[11];
	TFile *eff_f1 = new TFile(PBPB_OUTPUT_DIR + "mc_eff.root", "READ");
	for (int i = 0; i < 11; i++) {
		e[i]         = (TEfficiency *)eff_f1->Get(Form("eff_noSF_%.1f_%.1f",         s->cenlowlimit[i], s->cenhighlimit[i]));
		e_acoup[i]   = (TEfficiency *)eff_f1->Get(Form("eff_noSF_Acoup_%.1f_%.1f",   s->cenlowlimit[i], s->cenhighlimit[i]));
		e_acodown[i] = (TEfficiency *)eff_f1->Get(Form("eff_noSF_Acodown_%.1f_%.1f", s->cenlowlimit[i], s->cenhighlimit[i]));
	}

	TH1D *event_weight = new TH1D("event_weight", "event_weight", 1, 0, 1);

	Long64_t totalEntries = s->t1->GetEntries();
	std::cout << "entries is " << totalEntries << std::endl;

	// -- Main MC event loop --------------------------------------------------
	for (Long64_t i = 0; i < totalEntries; i++) {
		if (i % 1000 == 0) {
			auto now = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = now - start;
			double remaining = elapsed.count() * (totalEntries - i) / (i + 1);
			int hours = static_cast<int>(remaining) / 3600;
			int minutes = (static_cast<int>(remaining) % 3600) / 60;
			int seconds = static_cast<int>(remaining) % 60;
			std::cout << "Progress: " << (100.0 * i / totalEntries) << "% completed, "
			          << "ETA " << hours << "h " << minutes << "m " << seconds << "s\r"
			          << std::flush;
		}

		s->t1->GetEntry(i);

		if (!(s->evtSel[1])) continue;
		if (!(s->evtSel[2])) continue;
		if (!(s->evtSel[3])) continue;
		if (abs(s->bestvtxZ) > 15) continue;

		int hiBin = s->getcentrality(3);
		float eventweight = vzRW->reweightFactor(s->bestvtxZ) * vzRW->reweightFactorCent(hiBin)
		                  * s->Ncoll[hiBin] * (s->weightLHE_gen->at(1080) / 10000.0);
		event_weight->Fill(0.5, eventweight);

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

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(s->PhiD1[j] - s->PhiD2[j]))) / TMath::Pi();
			bool passesAco[3] = {true, true, true};
			if (s->pT[j] < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
			if (s->pT[j] < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
			if (s->pT[j] < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

			// Find the gen-level match for this reco candidate (if any)
			bool   isgenmatching   = false;
			int    matchedgenindex = -1;
			for (unsigned int gen_index = 0; gen_index < s->candSize_gen; gen_index++) {
				if (s->RecIdx_gen[gen_index] == (int)j) {
					isgenmatching   = true;
					matchedgenindex = gen_index;
					break;
				}
			}
			// version 0 skips non-gen-matched entries (no fake handling)
			if (!isgenmatching && version == 0) continue;

			for (int k = 0; k < s->centarraysize; k++) {
				if (centbinpositioncounter[k] == 0) continue;

				// --- Nominal + mass_range (Aco[0]) -------------------------
				if (passesAco[0]) {
					double efficiency = s->getEfficiency(e[k], s->y[j], s->pT[j]);
					template_FA_nominal_vaccum[k]->Fill(s->mass[j], eventweight / efficiency);

					double eval_at = isgenmatching ? s->Calc_Z_gen(matchedgenindex) : s->mass[j];
					for (int ms = 0; ms < nbins_mass_shift; ms++) {
						for (int sm = 0; sm < nbins_smear; sm++) {
							double r = t_ratio_raw[ms][sm][k]->Eval(eval_at);
							// version 1 skips the ratio weight on fakes; gen-matched
							// always applies r; version 2 applies r everywhere.
							double w = (isgenmatching || version == 2) ? eventweight * r / efficiency
							                                            : eventweight     / efficiency;
							template_FA_nominal[ms][sm][k]   ->Fill(s->mass[j], w);
							template_FA_mass_range[ms][sm][k]->Fill(s->mass[j], w);
						}
					}
				}

				// --- Aco systematic up (Aco[1]) -----------------------------
				if (passesAco[1]) {
					double efficiency_acoup = s->getEfficiency(e_acoup[k], s->y[j], s->pT[j]);
					double eval_at = isgenmatching ? s->Calc_Z_gen(matchedgenindex) : s->mass[j];
					for (int ms = 0; ms < nbins_mass_shift; ms++) {
						for (int sm = 0; sm < nbins_smear; sm++) {
							double r = t_ratio_raw[ms][sm][k]->Eval(eval_at);
							double w = (isgenmatching || version == 2) ? eventweight * r / efficiency_acoup
							                                            : eventweight     / efficiency_acoup;
							template_FA_acoup[ms][sm][k]->Fill(s->mass[j], w);
						}
					}
				}

				// --- Aco systematic down (Aco[2]) ---------------------------
				if (passesAco[2]) {
					double efficiency_acodown = s->getEfficiency(e_acodown[k], s->y[j], s->pT[j]);
					double eval_at = isgenmatching ? s->Calc_Z_gen(matchedgenindex) : s->mass[j];
					for (int ms = 0; ms < nbins_mass_shift; ms++) {
						for (int sm = 0; sm < nbins_smear; sm++) {
							double r = t_ratio_raw[ms][sm][k]->Eval(eval_at);
							double w = (isgenmatching || version == 2) ? eventweight * r / efficiency_acodown
							                                            : eventweight     / efficiency_acodown;
							template_FA_acodown[ms][sm][k]->Fill(s->mass[j], w);
						}
					}
				}
			}
		}
	}

	// -- Write output --------------------------------------------------------
	TFile *histogram_file = new TFile(output_path, "RECREATE");
	histogram_file->cd();
	std::cout << "\nWriting to " << output_path << std::endl;

	for (int i = 0; i < nbins_cent; i++) {
		template_FA_nominal_vaccum[i]->Write("", 2);
		for (int j = 0; j < nbins_mass_shift; j++) {
			for (int k = 0; k < nbins_smear; k++) {
				template_FA_nominal[j][k][i]   ->Write("", 2);
				template_FA_acoup[j][k][i]     ->Write("", 2);
				template_FA_acodown[j][k][i]   ->Write("", 2);
				template_FA_mass_range[j][k][i]->Write("", 2);
			}
		}
	}
	histogram_file->Close();
}

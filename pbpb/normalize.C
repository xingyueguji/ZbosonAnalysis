// =============================================================================
// normalize  (was plot_normalize)
// =============================================================================
// Walkthrough stage 03. Loads the signal MC, W, ttbar, and data histograms
// produced by stages 02 and 04 (and the same-sign background from stage 05),
// applies luminosity normalization and fix-negative-bin, builds the
// "normalized_mc / normalized_data / normalized_mc_bk" trio per centrality
// bin, and writes them into the per-variant FA_*.root files that the
// template factory (stage 06) consumes.
//
// Variants (selected by `opt`):
//   1 = nominal       3 = tnpD       5 = AcoDown      7 = HF up
//   2 = tnpU          4 = AcoUp      6 = mass range   8 = HF down
//
// The old `run_all.C` orchestrator just called this 8 times in a row; the
// walkthrough does the same loop now.
//
// Migrated from ~/ZBoson_18/plot_normalize.C — paths now reference
// pbpb/paths.h, the dropped `isEta` arg on compositeplot is gone, and
// setTDRStyle() is the free function from common/tdrStyle.C.
//
// PRUNE OPPORTUNITY: the 8 `if (opt == N)` switches that pick histogram
// names and the 8 `if (opt == N)` switches that pick the output file are
// begging for a table-driven loop keyed off the variant list in
// config/pipeline.conf. Deferred: that refactor pairs naturally with the
// stage 06 (templates) cleanup, where the same 9-element variant set lives.
// =============================================================================

#include "paths.h"
#include "../common/plotting_helper.h"
#include "../common/CMS_lumi.C"
#include "../common/tdrStyle.C"

#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"

#include <iostream>

void normalize(int opt = 1)
{
	TH1::SetDefaultSumw2();
	gSystem->mkdir(PBPB_OUTPUT_DIR + "normalized/", kTRUE);

	TFile *mc_signal = new TFile(PBPB_OUTPUT_DIR + "mc_signal.root", "READ");
	TFile *data_file = new TFile(PBPB_OUTPUT_DIR + "data_file.root", "READ");
	TFile *mc_tt     = new TFile(PBPB_OUTPUT_DIR + "mc_tt.root",     "READ");
	TFile *mc_w      = new TFile(PBPB_OUTPUT_DIR + "mc_w.root",      "READ");

	TFile *f_FA_nominal    = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_nominal.root",    "UPDATE");
	TFile *f_FA_tnpU       = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_tnpU.root",       "UPDATE");
	TFile *f_FA_tnpD       = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_tnpD.root",       "UPDATE");
	TFile *f_FA_Acoup      = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_acoup.root",      "UPDATE");
	TFile *f_FA_Acodown    = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_acodown.root",    "UPDATE");
	TFile *f_FA_mass_range = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_mass_range.root", "UPDATE");
	TFile *f_FA_HF_up      = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_HF_up.root",      "UPDATE");
	TFile *f_FA_HF_down    = new TFile(PBPB_OUTPUT_DIR + "normalized/FA_HF_down.root",    "UPDATE");

	TH1D *h_FA_mcsignal[11];
	TH1D *h_FA_mcW[11];
	TH1D *h_FA_mctt[11];
	TH1D *h_FA_mctau[11];
	TH1D *h_FA_data[11];
	TH1D *h_FA_samesign[11];

	for (int i = 0; i < 11; i++) {
		if (opt == 1) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_nominal_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_nominal_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_nominal_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_nominal_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_nominal_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_nominal_%i", i));
		}
		if (opt == 2) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_nominal_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_nominal_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_nominal_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_nominal_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_tnpU_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_tnpU_%i", i));
		}
		if (opt == 3) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_nominal_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_nominal_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_nominal_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_nominal_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_tnpD_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_tnpD_%i", i));
		}
		if (opt == 4) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_AcoUp_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_AcoUp_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_AcoUp_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_AcoUp_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_AcoUp_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_acoup_%i", i));
		}
		if (opt == 5) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_AcoDown_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_AcoDown_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_AcoDown_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_AcoDown_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_AcoDown_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_acodown_%i", i));
		}
		if (opt == 6) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_mass_range_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_mass_range_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_mass_range_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_mass_range_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_mass_range_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_mass_range_%i", i));
		}
		if (opt == 7) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_nominal_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_nominal_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_nominal_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_nominal_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_HF_up_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_HF_up_%i", i));
		}
		if (opt == 8) {
			h_FA_mcsignal[i] = (TH1D *)mc_signal->Get(Form("FA_nominal_%i", i));
			h_FA_mcW[i]      = (TH1D *)mc_w     ->Get(Form("FA_nominal_%i", i));
			h_FA_mctt[i]     = (TH1D *)mc_tt    ->Get(Form("FA_nominal_%i", i));
			h_FA_mctau[i]    = (TH1D *)mc_signal->Get(Form("FA_tau_nominal_%i", i));
			h_FA_data[i]     = (TH1D *)data_file->Get(Form("FA_HF_down_%i", i));
			h_FA_samesign[i] = (TH1D *)mc_signal->Get(Form("samesign_FA_HF_down_%i", i));
		}
	}

	TH1D *h_DY_weight = (TH1D *)mc_signal->Get("event_weight");
	TH1D *h_tt_weight = (TH1D *)mc_tt    ->Get("event_weight");
	TH1D *h_W_weight  = (TH1D *)mc_w     ->Get("event_weight");

	double w_norm  = h_W_weight ->Integral();
	double tt_norm = h_tt_weight->Integral();
	double dy_norm = h_DY_weight->Integral();

	plotting_helper *ovo = new plotting_helper();
	setTDRStyle();   // free function from common/tdrStyle.C

	TH1D *h_normalized_data_FA[11];
	TH1D *h_normalized_mc_FA[11];
	TH1D *h_normalized_mc_bk_FA[11];
	TH1D *h_total_mc_30bins_FA[11];
	TH1D *h_total_mc_120bins_FA[11];
	TH1D *h_normalized_mc_bk_FA_no_SS[11];

	for (int i = 0; i < 11; i++) {
		ovo->fixnegativebin(h_FA_mcsignal[i]);
		ovo->fixnegativebin(h_FA_mcW[i]);
		ovo->fixnegativebin(h_FA_mctt[i]);
		ovo->fixnegativebin(h_FA_mctau[i]);
		ovo->fixnegativebin(h_FA_data[i]);
		ovo->fixnegativebin(h_FA_samesign[i]);

		ovo->luminormalize(h_FA_mcW[i],      2, w_norm);
		ovo->luminormalize(h_FA_mctt[i],     3, tt_norm);
		ovo->luminormalize(h_FA_mctau[i],    1, dy_norm);
		ovo->luminormalize(h_FA_mcsignal[i], 1, dy_norm);
		ovo->luminormalize(h_FA_samesign[i], 1, dy_norm);

		h_normalized_data_FA[i] = (TH1D *)h_FA_data[i]->Clone();

		h_normalized_mc_FA[i] = (TH1D *)h_FA_mcsignal[i]->Clone();
		h_normalized_mc_FA[i]->Add(h_FA_mcW[i],      1);
		h_normalized_mc_FA[i]->Add(h_FA_mctt[i],     1);
		h_normalized_mc_FA[i]->Add(h_FA_mctau[i],    1);
		h_normalized_mc_FA[i]->Add(h_FA_samesign[i], 1);

		h_normalized_mc_bk_FA[i] = (TH1D *)h_FA_mcW[i]->Clone();
		h_normalized_mc_bk_FA[i]->Add(h_FA_mctt[i],     1);
		h_normalized_mc_bk_FA[i]->Add(h_FA_mctau[i],    1);
		h_normalized_mc_bk_FA[i]->Add(h_FA_samesign[i], 1);

		h_normalized_mc_bk_FA_no_SS[i] = (TH1D *)h_FA_mcW[i]->Clone();
		h_normalized_mc_bk_FA_no_SS[i]->Add(h_FA_mctt[i],  1);
		h_normalized_mc_bk_FA_no_SS[i]->Add(h_FA_mctau[i], 1);

		h_total_mc_120bins_FA[i] = (TH1D *)h_FA_mcW[i]->Clone();
		h_total_mc_120bins_FA[i]->Add(h_FA_mctt[i]);
		h_total_mc_120bins_FA[i]->Add(h_FA_mctau[i]);
		h_total_mc_120bins_FA[i]->Add(h_FA_mcsignal[i]);
		h_total_mc_120bins_FA[i]->Add(h_FA_samesign[i]);

		ovo->areanormalize(h_normalized_data_FA[i]);
		ovo->areanormalize(h_normalized_mc_FA[i]);

		double norm_120 = h_total_mc_120bins_FA[i]->Integral("width");
		h_normalized_mc_bk_FA[i]      ->Scale(1.0 / norm_120);
		h_normalized_mc_bk_FA_no_SS[i]->Scale(1.0 / norm_120);

		if (opt == 1) {
			f_FA_nominal->cd();
			h_normalized_mc_bk_FA_no_SS[i]->Write(Form("h_normalized_mc_bk_FA_no_SS_%i", i));
		}

		h_FA_mcW[i]     ->Rebin(4);
		h_FA_mctt[i]    ->Rebin(4);
		h_FA_mctau[i]   ->Rebin(4);
		h_FA_mcsignal[i]->Rebin(4);
		h_FA_data[i]    ->Rebin(4);
		h_FA_samesign[i]->Rebin(4);

		h_total_mc_30bins_FA[i] = (TH1D *)h_FA_mcW[i]->Clone();
		h_total_mc_30bins_FA[i]->Add(h_FA_mctt[i]);
		h_total_mc_30bins_FA[i]->Add(h_FA_mctau[i]);
		h_total_mc_30bins_FA[i]->Add(h_FA_mcsignal[i]);
		h_total_mc_30bins_FA[i]->Add(h_FA_samesign[i]);

		double norm_30 = h_total_mc_30bins_FA[i]->Integral("width");
		h_FA_mcW[i]     ->Scale(1.0 / norm_30);
		h_FA_mctt[i]    ->Scale(1.0 / norm_30);
		h_FA_mctau[i]   ->Scale(1.0 / norm_30);
		h_FA_mcsignal[i]->Scale(1.0 / norm_30);
		h_FA_samesign[i]->Scale(1.0 / norm_30);

		ovo->areanormalize(h_FA_data[i]);

		// compositeplot signature changed (dropped isEta param — FA only;
		// dropped `opt` switch — now takes the output dir, mkdirs it, and
		// writes composite_<i>.pdf into it). Variant name comes from the
		// canonical pipeline.conf set; output goes to PBPB_PLOTS_DIR.
		TString variant_name;
		switch (opt) {
			case 1: variant_name = "nominal";   break;
			case 2: variant_name = "tnpU";      break;
			case 3: variant_name = "tnpD";      break;
			case 4: variant_name = "acoup";     break;
			case 5: variant_name = "acodown";   break;
			case 6: variant_name = "massrange"; break;
			case 7: variant_name = "HFup";      break;
			case 8: variant_name = "HFdown";    break;
		}
		const TString out_dir = PBPB_PLOTS_DIR + "composite/" + variant_name + "/";
		ovo->compositeplot(h_FA_data[i], h_FA_mcsignal[i], h_FA_samesign[i],
		                   h_FA_mctau[i], h_FA_mcW[i], h_FA_mctt[i], i, out_dir);

		if (opt == 1) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_nominal);
		if (opt == 2) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_tnpU);
		if (opt == 3) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_tnpD);
		if (opt == 4) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_Acoup);
		if (opt == 5) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_Acodown);
		if (opt == 6) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_mass_range);
		if (opt == 7) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_HF_up);
		if (opt == 8) ovo->savehistogram(h_normalized_mc_FA[i], h_normalized_data_FA[i], h_normalized_mc_bk_FA[i], i, f_FA_HF_down);
	}
}

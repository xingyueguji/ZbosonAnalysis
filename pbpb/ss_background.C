// =============================================================================
// ss_background  (was get_ss_bk)
// =============================================================================
// Walkthrough stage 05. For every (centrality, systematic variant), takes
// the data SS/OS ratio per mass bin and multiplies it onto the MC OS
// distribution to produce an estimated SS background shape. The output is
// written back into mc_signal.root under keys samesign_FA_<variant>_<cent>.
//
// Reads data_file.root (produced by stage 04) and mc_signal.root (produced
// by stage 02). The mc_signal.root file is opened UPDATE so the samesign_*
// keys land next to the existing FA_* templates.
//
// Migrated from ~/ZBoson_18/get_ss_bk.C — paths now reference pbpb/paths.h.
// No behavioral change.
//
// PRUNE OPPORTUNITY: the 8 nearly-identical (variant) blocks computing
// ratios + estimates could collapse into a single loop over a variant
// table — same refactor as in normalize.C / templates.C.
// =============================================================================

#include "paths.h"

#include "TFile.h"
#include "TH1D.h"

#include <iostream>

void ss_background()
{
	TH1::SetDefaultSumw2();
	int nbins = 120;

	TFile *mc_file   = new TFile(PBPB_OUTPUT_DIR + "mc_signal.root", "UPDATE");
	TFile *data_file = new TFile(PBPB_OUTPUT_DIR + "data_file.root", "READ");

	TH1D *FA_nominal[11], *FA_AcoUp[11], *FA_AcoDown[11], *FA_tnpU[11], *FA_tnpD[11];
	TH1D *FA_mass_range[11], *FA_HF_up[11], *FA_HF_down[11];

	TH1D *FA_ss_nominal[11], *FA_ss_AcoUp[11], *FA_ss_AcoDown[11], *FA_ss_tnpU[11], *FA_ss_tnpD[11];
	TH1D *FA_ss_mass_range[11], *FA_ss_HF_up[11], *FA_ss_HF_down[11];

	TH1D *FA_mc_nominal[11], *FA_mc_AcoUp[11], *FA_mc_AcoDown[11], *FA_mc_mass_range[11];

	TH1D *h_ratio_FA_nominal[11], *h_ratio_FA_tnpU[11], *h_ratio_FA_tnpD[11];
	TH1D *h_ratio_FA_acoup[11], *h_ratio_FA_acodown[11];
	TH1D *h_ratio_FA_mass_range[11], *h_ratio_FA_HF_up[11], *h_ratio_FA_HF_down[11];

	for (int i = 0; i < 11; i++) {
		FA_mc_nominal[i]    = (TH1D *)mc_file->Get(Form("FA_nominal_%i", i));
		FA_mc_AcoUp[i]      = (TH1D *)mc_file->Get(Form("FA_AcoUp_%i", i));
		FA_mc_AcoDown[i]    = (TH1D *)mc_file->Get(Form("FA_AcoDown_%i", i));
		FA_mc_mass_range[i] = (TH1D *)mc_file->Get(Form("FA_mass_range_%i", i));

		FA_nominal[i]    = (TH1D *)data_file->Get(Form("FA_nominal_%i", i));
		FA_AcoUp[i]      = (TH1D *)data_file->Get(Form("FA_AcoUp_%i", i));
		FA_AcoDown[i]    = (TH1D *)data_file->Get(Form("FA_AcoDown_%i", i));
		FA_tnpU[i]       = (TH1D *)data_file->Get(Form("FA_tnpU_%i", i));
		FA_tnpD[i]       = (TH1D *)data_file->Get(Form("FA_tnpD_%i", i));
		FA_mass_range[i] = (TH1D *)data_file->Get(Form("FA_mass_range_%i", i));
		FA_HF_up[i]      = (TH1D *)data_file->Get(Form("FA_HF_up_%i", i));
		FA_HF_down[i]    = (TH1D *)data_file->Get(Form("FA_HF_down_%i", i));

		FA_ss_nominal[i]    = (TH1D *)data_file->Get(Form("FA_ss_nominal_%i", i));
		FA_ss_AcoUp[i]      = (TH1D *)data_file->Get(Form("FA_ss_AcoUp_%i", i));
		FA_ss_AcoDown[i]    = (TH1D *)data_file->Get(Form("FA_ss_AcoDown_%i", i));
		FA_ss_tnpU[i]       = (TH1D *)data_file->Get(Form("FA_ss_tnpU_%i", i));
		FA_ss_tnpD[i]       = (TH1D *)data_file->Get(Form("FA_ss_tnpD_%i", i));
		FA_ss_mass_range[i] = (TH1D *)data_file->Get(Form("FA_ss_mass_range_%i", i));
		FA_ss_HF_up[i]      = (TH1D *)data_file->Get(Form("FA_ss_HF_up_%i", i));
		FA_ss_HF_down[i]    = (TH1D *)data_file->Get(Form("FA_ss_HF_down_%i", i));

		h_ratio_FA_nominal[i]    = new TH1D(Form("ratio_FA_nominal_%i", i),    "", 120, 60, 120);
		h_ratio_FA_tnpU[i]       = new TH1D(Form("ratio_FA_tnpU_%i", i),       "", 120, 60, 120);
		h_ratio_FA_tnpD[i]       = new TH1D(Form("ratio_FA_tnpD_%i", i),       "", 120, 60, 120);
		h_ratio_FA_acoup[i]      = new TH1D(Form("ratio_FA_acoup_%i", i),      "", 120, 60, 120);
		h_ratio_FA_acodown[i]    = new TH1D(Form("ratio_FA_acodown_%i", i),    "", 120, 60, 120);
		h_ratio_FA_mass_range[i] = new TH1D(Form("ratio_FA_mass_range_%i", i), "", 80,  70, 110);
		h_ratio_FA_HF_up[i]      = new TH1D(Form("ratio_FA_HF_up_%i", i),      "", 120, 60, 120);
		h_ratio_FA_HF_down[i]    = new TH1D(Form("ratio_FA_HF_down_%i", i),    "", 120, 60, 120);
	}

	auto safe_ratio = [](double num, double den) {
		return (den > 0) ? num / den : 0.0;
	};

	for (int i = 0; i < 11; i++) {
		// mass_range uses the 80-bin shape (70..110)
		for (int j = 1; j <= 80; j++) {
			double mc_os = FA_mc_mass_range[i]->GetBinContent(j);
			double d_os  = FA_mass_range[i]   ->GetBinContent(j);
			double d_ss  = FA_ss_mass_range[i]->GetBinContent(j);
			double r     = safe_ratio(d_ss, d_os);
			double est   = mc_os * r;
			if (est >= 0) h_ratio_FA_mass_range[i]->SetBinContent(j, est);
		}

		// nominal + variants use the 120-bin shape (60..120)
		for (int j = 1; j <= 120; j++) {
			double r_nom     = safe_ratio(FA_ss_nominal[i]->GetBinContent(j), FA_nominal[i]->GetBinContent(j));
			double r_tnpU    = safe_ratio(FA_ss_tnpU[i]   ->GetBinContent(j), FA_tnpU[i]   ->GetBinContent(j));
			double r_tnpD    = safe_ratio(FA_ss_tnpD[i]   ->GetBinContent(j), FA_tnpD[i]   ->GetBinContent(j));
			double r_acoup   = safe_ratio(FA_ss_AcoUp[i]  ->GetBinContent(j), FA_AcoUp[i]  ->GetBinContent(j));
			double r_acodown = safe_ratio(FA_ss_AcoDown[i]->GetBinContent(j), FA_AcoDown[i]->GetBinContent(j));
			double r_HF_up   = safe_ratio(FA_ss_HF_up[i]  ->GetBinContent(j), FA_HF_up[i]  ->GetBinContent(j));
			double r_HF_down = safe_ratio(FA_ss_HF_down[i]->GetBinContent(j), FA_HF_down[i]->GetBinContent(j));

			// NOTE: no FA_mc_tnpU / FA_mc_tnpD — those variants reuse FA_mc_nominal
			// as the OS template (matches behavior of the old macro).
			double mc_nom    = FA_mc_nominal[i] ->GetBinContent(j);
			double mc_acoup  = FA_mc_AcoUp[i]   ->GetBinContent(j);
			double mc_acodwn = FA_mc_AcoDown[i] ->GetBinContent(j);

			double est_nom     = mc_nom    * r_nom;
			double est_tnpU    = mc_nom    * r_tnpU;
			double est_tnpD    = mc_nom    * r_tnpD;
			double est_acoup   = mc_acoup  * r_acoup;
			double est_acodown = mc_acodwn * r_acodown;
			double est_HF_up   = mc_nom    * r_HF_up;
			double est_HF_down = mc_nom    * r_HF_down;

			if (est_nom     >= 0) h_ratio_FA_nominal[i] ->SetBinContent(j, est_nom);
			if (est_tnpU    >= 0) h_ratio_FA_tnpU[i]    ->SetBinContent(j, est_tnpU);
			if (est_tnpD    >= 0) h_ratio_FA_tnpD[i]    ->SetBinContent(j, est_tnpD);
			if (est_acoup   >= 0) h_ratio_FA_acoup[i]   ->SetBinContent(j, est_acoup);
			if (est_acodown >= 0) h_ratio_FA_acodown[i] ->SetBinContent(j, est_acodown);
			if (est_HF_up   >= 0) h_ratio_FA_HF_up[i]   ->SetBinContent(j, est_HF_up);
			if (est_HF_down >= 0) h_ratio_FA_HF_down[i] ->SetBinContent(j, est_HF_down);
		}
	}

	mc_file->cd();
	for (int i = 0; i < 11; i++) {
		h_ratio_FA_nominal[i]   ->Write(Form("samesign_FA_nominal_%i", i),    2);
		h_ratio_FA_tnpU[i]      ->Write(Form("samesign_FA_tnpU_%i", i),       2);
		h_ratio_FA_tnpD[i]      ->Write(Form("samesign_FA_tnpD_%i", i),       2);
		h_ratio_FA_acoup[i]     ->Write(Form("samesign_FA_acoup_%i", i),      2);
		h_ratio_FA_acodown[i]   ->Write(Form("samesign_FA_acodown_%i", i),    2);
		h_ratio_FA_HF_up[i]     ->Write(Form("samesign_FA_HF_up_%i", i),      2);
		h_ratio_FA_HF_down[i]   ->Write(Form("samesign_FA_HF_down_%i", i),    2);
		h_ratio_FA_mass_range[i]->Write(Form("samesign_FA_mass_range_%i", i), 2);
	}
	mc_file  ->Close();
	data_file->Close();
}

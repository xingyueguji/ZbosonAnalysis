// =============================================================================
// efficiency  (was get_mc_eff)
// =============================================================================
// Walkthrough stage 01. Computes 2D (rapidity x pT) reconstruction efficiency
// for Z -> mu+ mu- in PbPb MC, split into 11 centrality bins. Also writes the
// nominal + 6 systematic variants (TnP up/down, acoupling up/down, no-SF
// nominal/up/down). Output is used to correct PbPb data later.
//
// Migrated from ~/ZBoson_18/get_mc_eff.C — paths now reference pbpb/paths.h.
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

void efficiency()
{
	gSystem->Load(PBPB_HEADER_DIR + "libDict.so");
	gSystem->mkdir(PBPB_OUTPUT_DIR, kTRUE);
	auto start = std::chrono::high_resolution_clock::now();

	MC_18 *mc_signal_obj = new MC_18();
	mc_signal_obj->SetupRootfile(1, 1);
	mc_signal_obj->SetupBranches(0);
	MuonTnP *tnp = new MuonTnP();
	MCReweight *vzRW = new MCReweight(
		(PBPB_WEIGHTS_DIR + "vzReweight.root").Data(),
		(PBPB_WEIGHTS_DIR + "centralityFlatteningWeight.root").Data());
	PtReweightSpectrum *spectrumRW = new PtReweightSpectrum(
		(PBPB_WEIGHTS_DIR + "ptSpectrumReweighting.root").Data());

	TH1::SetDefaultSumw2();

	const int centarraysize = 11;

	TH2D *recoEff_pass[centarraysize];
	TH2D *recoEff_all[centarraysize];
	TH2D *recoEff[centarraysize];

	TH2D *recoEff_U_pass[centarraysize];
	TH2D *recoEff_U[centarraysize];

	TH2D *recoEff_D_pass[centarraysize];
	TH2D *recoEff_D[centarraysize];

	TH2D *recoEff_Acoup_pass[centarraysize];
	TH2D *recoEff_Acoup[centarraysize];

	TH2D *recoEff_Acodown_pass[centarraysize];
	TH2D *recoEff_Acodown[centarraysize];

	TH2D *recoEff_pass_noSF[centarraysize];
	TH2D *recoEff_all_noSF[centarraysize];
	TH2D *recoEff_noSF[centarraysize];

	TH2D *recoEff_pass_noSF_Acoup[centarraysize];
	TH2D *recoEff_noSF_Acoup[centarraysize];

	TH2D *recoEff_pass_noSF_Acodown[centarraysize];
	TH2D *recoEff_noSF_Acodown[centarraysize];

	TEfficiency *eff[centarraysize];
	TEfficiency *eff_noSF[centarraysize];
	TEfficiency *eff_U[centarraysize];
	TEfficiency *eff_D[centarraysize];
	TEfficiency *eff_Acoup[centarraysize];
	TEfficiency *eff_noSF_Acoup[centarraysize];
	TEfficiency *eff_Acodown[centarraysize];
	TEfficiency *eff_noSF_Acodown[centarraysize];

	const int nrapiditybins = 16;
	const int nptbins = 9;
	int hiBin = 0;
	double ptbin[nptbins] = {0, 1.0, 3.0, 5.0, 10.0, 20.0, 40.0, 70.0, 200};

	for (unsigned int i = 0; i < centarraysize; i++)
	{
		recoEff_pass[i] = new TH2D(Form("recoEff_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_all[i] = new TH2D(Form("recoEff_all_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_pass_noSF[i] = new TH2D(Form("recoEff_pass_noSF_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_all_noSF[i] = new TH2D(Form("recoEff_all_noSF_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);

		recoEff_U_pass[i] = new TH2D(Form("recoEff_U_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_D_pass[i] = new TH2D(Form("recoEff_D_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);

		recoEff_Acoup_pass[i] = new TH2D(Form("recoEff_Acoup_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_pass_noSF_Acoup[i] = new TH2D(Form("recoEff_pass_noSF_Acoup_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);

		recoEff_Acodown_pass[i] = new TH2D(Form("recoEff_Acodown_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
		recoEff_pass_noSF_Acodown[i] = new TH2D(Form("recoEff_pass_noSF_Acodown_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]), "", nrapiditybins, -2.4, 2.4, nptbins - 1, ptbin);
	}

	for (unsigned int i = 0; i < mc_signal_obj->t1->GetEntries(); i++)
	{
		mc_signal_obj->t1->GetEntry(i);

		double percentage = 100.0 * (i - 0) / (mc_signal_obj->t1->GetEntries() - 0);

		if ((i - 0) % 1000 == 0)
		{
			auto now = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = now - start;
			double remaining_time = elapsed.count() * (mc_signal_obj->t1->GetEntries() - i) / (i - 0 + 1);
			int hours = static_cast<int>(remaining_time) / 3600;
			int minutes = (static_cast<int>(remaining_time) % 3600) / 60;
			int seconds = static_cast<int>(remaining_time) % 60;
			std::cout << "Progress: " << percentage << "% completed, "
					  << "Estimated time remaining: "
					  << hours << "h " << minutes << "m " << seconds << "s\r"
					  << std::flush;
		}

		// Event selection cuts (filter indices: hfCoincFilter2Th4=1,
		// primaryVertexFilter=2, clusterCompatibilityFilter=3)
		if (!(mc_signal_obj->evtSel[1])) continue;
		if (!(mc_signal_obj->evtSel[2])) continue;
		if (!(mc_signal_obj->evtSel[3])) continue;
		if (abs(mc_signal_obj->bestvtxZ) > 15) continue;

		hiBin = mc_signal_obj->getcentrality(3);
		double eventweight = vzRW->reweightFactor(mc_signal_obj->bestvtxZ) * vzRW->reweightFactorCent(hiBin) * mc_signal_obj->Ncoll[hiBin] * mc_signal_obj->weightLHE_gen->at(1080) / 10000;

		for (unsigned int j = 0; j < mc_signal_obj->candSize_gen; j++)
		{
			if (mc_signal_obj->PID_gen[j] != 23) continue;
			if (mc_signal_obj->DecayID_gen[j] != 23) continue;
			if (abs(mc_signal_obj->y_gen[j]) > mc_signal_obj->etalimit) continue;

			double ptWeight = spectrumRW->getReweightFactorMuon(mc_signal_obj->pT_gen[j]);
			eventweight *= ptWeight;

			if (abs(mc_signal_obj->EtaD1_gen[j]) > mc_signal_obj->etalimit) continue;
			if (abs(mc_signal_obj->EtaD2_gen[j]) > mc_signal_obj->etalimit) continue;
			if (mc_signal_obj->pTD1_gen[j] < mc_signal_obj->ptlowlimit) continue;
			if (mc_signal_obj->pTD2_gen[j] < mc_signal_obj->ptlowlimit) continue;

			int centbinpositioncounter[11] = {};
			mc_signal_obj->CentBinSearching(centbinpositioncounter, hiBin);
			for (int k = 0; k < mc_signal_obj->centarraysize; k++)
			{
				if (centbinpositioncounter[k] != 0)
				{
					recoEff_all[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight);
					recoEff_all_noSF[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight);
				}
			}

			if (mc_signal_obj->RecIdx_gen[j] < 0) continue;
			int indx = mc_signal_obj->RecIdx_gen[j];

			if (mc_signal_obj->mass[indx] < mc_signal_obj->masslowlimit || mc_signal_obj->mass[indx] > mc_signal_obj->masshighlimit) continue;
			if (mc_signal_obj->pTD1[indx] < mc_signal_obj->ptlowlimit) continue;
			if (mc_signal_obj->pTD2[indx] < mc_signal_obj->ptlowlimit) continue;
			if (abs(mc_signal_obj->EtaD1[indx]) > mc_signal_obj->etalimit) continue;
			if (abs(mc_signal_obj->EtaD2[indx]) > mc_signal_obj->etalimit) continue;
			if (!(mc_signal_obj->tightMuon1Cut(indx, "POG") && mc_signal_obj->tightMuon2Cut(indx, "POG"))) continue;
			if (mc_signal_obj->VtxProb[indx] < 0.001) continue;

			float acoplanarity = 1 - TMath::Abs(TMath::ACos(TMath::Cos(mc_signal_obj->PhiD1[indx] - mc_signal_obj->PhiD2[indx]))) / TMath::Pi();
			bool passesAco[3] = {1, 1, 1};
			if (mc_signal_obj->pT[indx] < 1.25 && acoplanarity < 0.001)  passesAco[0] = false;
			if (mc_signal_obj->pT[indx] < 1.25 && acoplanarity < 0.0015) passesAco[1] = false;
			if (mc_signal_obj->pT[indx] < 1.25 && acoplanarity < 0.0005) passesAco[2] = false;

			bool isDaughter1Trigger = mc_signal_obj->trigMuon1->at(6).at(indx); // 6 = HLT_HIL3Mu12
			bool isDaughter2Trigger = mc_signal_obj->trigMuon2->at(6).at(indx);
			if (!(isDaughter1Trigger || isDaughter2Trigger)) continue;

			bool isOppositeSign = mc_signal_obj->chargeD1[indx] != mc_signal_obj->chargeD2[indx];
			if (!isOppositeSign) continue;

			float scaleFactor  = tnp->getZSF(mc_signal_obj->pTD1_gen[j], mc_signal_obj->EtaD1_gen[j], mc_signal_obj->pTD2_gen[j], mc_signal_obj->EtaD2_gen[j], (int)(hiBin / 2),  0, true);
			float scaleFactorU = tnp->getZSF(mc_signal_obj->pTD1_gen[j], mc_signal_obj->EtaD1_gen[j], mc_signal_obj->pTD2_gen[j], mc_signal_obj->EtaD2_gen[j], (int)(hiBin / 2),  1, true);
			float scaleFactorD = tnp->getZSF(mc_signal_obj->pTD1_gen[j], mc_signal_obj->EtaD1_gen[j], mc_signal_obj->pTD2_gen[j], mc_signal_obj->EtaD2_gen[j], (int)(hiBin / 2), -1, true);

			for (int k = 0; k < mc_signal_obj->centarraysize; k++)
			{
				if (centbinpositioncounter[k] != 0)
				{
					if (mc_signal_obj->pT_gen[j] < ptbin[8] && abs(mc_signal_obj->y_gen[j]) < 2.4)
					{
						if (passesAco[0])
						{
							recoEff_pass[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight * scaleFactor);
							recoEff_U_pass[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight * scaleFactorU);
							recoEff_D_pass[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight * scaleFactorD);
							recoEff_pass_noSF[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight);
						}
						if (passesAco[1])
						{
							recoEff_Acoup_pass[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight * scaleFactor);
							recoEff_pass_noSF_Acoup[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight);
						}
						if (passesAco[2])
						{
							recoEff_Acodown_pass[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight * scaleFactor);
							recoEff_pass_noSF_Acodown[k]->Fill(mc_signal_obj->y_gen[j], mc_signal_obj->pT_gen[j], eventweight);
						}
					}
				}
			}
		}
	}

	for (int i = 0; i < centarraysize; i++)
	{
		std::cout << "Now checking the consistency of histogram " << i << std::endl;
		mc_signal_obj->forceConsistency(recoEff_pass[i],            recoEff_all[i]);
		mc_signal_obj->forceConsistency(recoEff_pass_noSF[i],       recoEff_all_noSF[i]);
		mc_signal_obj->forceConsistency(recoEff_pass_noSF_Acoup[i], recoEff_all_noSF[i]);
		mc_signal_obj->forceConsistency(recoEff_pass_noSF_Acodown[i], recoEff_all_noSF[i]);
		mc_signal_obj->forceConsistency(recoEff_U_pass[i],          recoEff_all[i]);
		mc_signal_obj->forceConsistency(recoEff_D_pass[i],          recoEff_all[i]);
		mc_signal_obj->forceConsistency(recoEff_Acoup_pass[i],      recoEff_all[i]);
		mc_signal_obj->forceConsistency(recoEff_Acodown_pass[i],    recoEff_all[i]);

		recoEff[i]              = (TH2D *)recoEff_pass[i]            ->Clone(Form("recoEff_%.1f_%.1f",              mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_noSF[i]         = (TH2D *)recoEff_pass_noSF[i]       ->Clone(Form("recoEff_noSF_%.1f_%.1f",         mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_U[i]            = (TH2D *)recoEff_U_pass[i]          ->Clone(Form("recoEff_U_pass_%.1f_%.1f",       mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_D[i]            = (TH2D *)recoEff_D_pass[i]          ->Clone(Form("recoEff_D_pass_%.1f_%.1f",       mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_Acoup[i]        = (TH2D *)recoEff_Acoup_pass[i]      ->Clone(Form("recoEff_Acoup_pass_%.1f_%.1f",   mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_Acodown[i]      = (TH2D *)recoEff_Acodown_pass[i]    ->Clone(Form("recoEff_Acodown_pass_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_noSF_Acoup[i]   = (TH2D *)recoEff_pass_noSF_Acoup[i] ->Clone(Form("recoEff_pass_noSF_Acoup_%.1f_%.1f",   mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		recoEff_noSF_Acodown[i] = (TH2D *)recoEff_pass_noSF_Acodown[i]->Clone(Form("recoEff_pass_noSF_Acodown_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));

		recoEff[i]             ->Divide(recoEff_all[i]);
		recoEff_noSF[i]        ->Divide(recoEff_all_noSF[i]);
		recoEff_U[i]           ->Divide(recoEff_all[i]);
		recoEff_D[i]           ->Divide(recoEff_all[i]);
		recoEff_Acoup[i]       ->Divide(recoEff_all[i]);
		recoEff_Acodown[i]     ->Divide(recoEff_all[i]);
		recoEff_noSF_Acoup[i]  ->Divide(recoEff_all_noSF[i]);
		recoEff_noSF_Acodown[i]->Divide(recoEff_all_noSF[i]);

		if (TEfficiency::CheckConsistency(*(recoEff_pass[i]), *(recoEff_all[i]), "w")) {
			eff[i] = new TEfficiency(*(recoEff_pass[i]), *(recoEff_all[i]));
			eff[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff[i]->SetName(Form("eff_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_pass_noSF[i]), *(recoEff_all_noSF[i]), "w")) {
			eff_noSF[i] = new TEfficiency(*(recoEff_pass_noSF[i]), *(recoEff_all_noSF[i]));
			eff_noSF[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_noSF[i]->SetName(Form("eff_noSF_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_U_pass[i]), *(recoEff_all[i]), "w")) {
			eff_U[i] = new TEfficiency(*(recoEff_U_pass[i]), *(recoEff_all[i]));
			eff_U[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_U[i]->SetName(Form("eff_U_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_D_pass[i]), *(recoEff_all[i]), "w")) {
			eff_D[i] = new TEfficiency(*(recoEff_D_pass[i]), *(recoEff_all[i]));
			eff_D[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_D[i]->SetName(Form("eff_D_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_Acoup_pass[i]), *(recoEff_all[i]), "w")) {
			eff_Acoup[i] = new TEfficiency(*(recoEff_Acoup_pass[i]), *(recoEff_all[i]));
			eff_Acoup[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_Acoup[i]->SetName(Form("eff_Acoup_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_Acodown_pass[i]), *(recoEff_all[i]), "w")) {
			eff_Acodown[i] = new TEfficiency(*(recoEff_Acodown_pass[i]), *(recoEff_all[i]));
			eff_Acodown[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_Acodown[i]->SetName(Form("eff_Acodown_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_pass_noSF_Acoup[i]), *(recoEff_all_noSF[i]), "w")) {
			eff_noSF_Acoup[i] = new TEfficiency(*(recoEff_pass_noSF_Acoup[i]), *(recoEff_all_noSF[i]));
			eff_noSF_Acoup[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_noSF_Acoup[i]->SetName(Form("eff_noSF_Acoup_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
		if (TEfficiency::CheckConsistency(*(recoEff_pass_noSF_Acodown[i]), *(recoEff_all_noSF[i]), "w")) {
			eff_noSF_Acodown[i] = new TEfficiency(*(recoEff_pass_noSF_Acodown[i]), *(recoEff_all_noSF[i]));
			eff_noSF_Acodown[i]->SetStatisticOption(TEfficiency::kBJeffrey);
			eff_noSF_Acodown[i]->SetName(Form("eff_noSF_Acodown_%.1f_%.1f", mc_signal_obj->cenlowlimit[i], mc_signal_obj->cenhighlimit[i]));
		}
	}

	TFile *f1 = new TFile(PBPB_OUTPUT_DIR + "mc_eff.root", "UPDATE");
	f1->cd();
	for (int i = 0; i < centarraysize; i++)
	{
		recoEff[i]                ->Write("", 2);
		recoEff_pass[i]           ->Write("", 2);
		recoEff_all[i]            ->Write("", 2);

		recoEff_noSF[i]           ->Write("", 2);
		recoEff_pass_noSF[i]      ->Write("", 2);
		recoEff_all_noSF[i]       ->Write("", 2);

		recoEff_U_pass[i]         ->Write("", 2);
		recoEff_D_pass[i]         ->Write("", 2);
		recoEff_U[i]              ->Write("", 2);
		recoEff_D[i]              ->Write("", 2);

		recoEff_Acoup_pass[i]     ->Write("", 2);
		recoEff_Acoup[i]          ->Write("", 2);

		recoEff_Acodown_pass[i]   ->Write("", 2);
		recoEff_Acodown[i]        ->Write("", 2);

		recoEff_pass_noSF_Acoup[i]->Write("", 2);
		recoEff_noSF_Acoup[i]     ->Write("", 2);

		recoEff_pass_noSF_Acodown[i]->Write("", 2);
		recoEff_noSF_Acodown[i]   ->Write("", 2);

		eff[i]            ->Write("", 2);
		eff_noSF[i]       ->Write("", 2);
		eff_U[i]          ->Write("", 2);
		eff_D[i]          ->Write("", 2);
		eff_Acoup[i]      ->Write("", 2);
		eff_noSF_Acoup[i] ->Write("", 2);
		eff_Acodown[i]    ->Write("", 2);
		eff_noSF_Acodown[i]->Write("", 2);
	}
	f1->Close();
}

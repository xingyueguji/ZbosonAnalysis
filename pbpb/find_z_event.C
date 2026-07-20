// =============================================================================
// find_z_event  —  event-display candidate finder (diagnostic, NOT a pipeline stage)
// =============================================================================
// One-off lookup: scan the PbPb opposite-sign data skim for the Z->mumu
// candidate in 0-10% centrality whose RECONSTRUCTED dimuon mass is closest to
// the PDG Z pole (91.1876 GeV), applying the exact same selection as
// pbpb/data_skim.C (stage 03). Prints the run/lumi/event coordinates and the
// full kinematics needed to seed an event display.
//
// The analysis MC_18 branch setup does NOT read RunNb/LSNb/EventNb (the mass
// histograms don't need them), so we enable those + a few detector-level
// branches directly on the same TTree after SetupBranches().
//
//   root -b -q -l 'pbpb/find_z_event.C+'
// =============================================================================

#include "MC_18.h"
#include "paths.h"

#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include "TLorentzVector.h"
#include "TSystem.h"

#include <iostream>
#include <algorithm>
#include <vector>
#include <cstdio>

namespace {
constexpr double kZpdg     = 91.1876;  // PDG Z mass (GeV)
constexpr double kMuMass   = 0.1056583755;
constexpr double kCentLoPct = 0.0;     // 0-10% centrality window
constexpr double kCentHiPct = 10.0;
constexpr int    kNReport  = 8;        // how many closest candidates to list

struct Cand {
  double dm;             // |mass - PDG|
  double mass;           // stored reco dimuon mass
  double massLV;         // mass rebuilt from muon 4-vectors (cross-check)
  UInt_t run, ls, evt;
  Long64_t entry;        // TTree entry index
  int      j;            // candidate index within the event
  int      hiBin;        // centrality 0-200
  double   pT, eta, phi, y, vtxProb;
  double   pTD1, etaD1, phiD1; int chD1;
  double   pTD2, etaD2, phiD2; int chD2;
  double   aco;
  // event-level extras for the display
  Short_t  nPV;
  double   vx, vy, vz;
  double   hfP, hfM, zdcP, zdcM;
  int      ntrkoff;
};
}

void find_z_event()
{
  gSystem->Load(PBPB_HEADER_DIR + "libDict.so");

  MC_18 *data = new MC_18();
  data->SetupRootfile(4, 0);   // 4 = opposite-sign data skim
  data->SetupBranches(1);

  // --- enable + bind the event-identifier / detector branches MC_18 skips ---
  UInt_t  RunNb = 0, LSNb = 0, EventNb = 0;
  Short_t nPV = 0;
  Float_t bestvtxX = 0, bestvtxY = 0;
  Float_t ZDCPlus = 0, ZDCMinus = 0;
  Int_t   Ntrkoffline = 0;
  const char *extra[] = {"RunNb","LSNb","EventNb","nPV","bestvtxX","bestvtxY",
                         "ZDCPlus","ZDCMinus","Ntrkoffline"};
  for (auto b : extra) data->t1->SetBranchStatus(b, 1);
  data->t1->SetBranchAddress("RunNb",       &RunNb);
  data->t1->SetBranchAddress("LSNb",        &LSNb);
  data->t1->SetBranchAddress("EventNb",     &EventNb);
  data->t1->SetBranchAddress("nPV",         &nPV);
  data->t1->SetBranchAddress("bestvtxX",    &bestvtxX);
  data->t1->SetBranchAddress("bestvtxY",    &bestvtxY);
  data->t1->SetBranchAddress("ZDCPlus",     &ZDCPlus);
  data->t1->SetBranchAddress("ZDCMinus",    &ZDCMinus);
  data->t1->SetBranchAddress("Ntrkoffline", &Ntrkoffline);

  std::vector<Cand> cands;
  Long64_t nentries = data->t1->GetEntries();
  std::cout << "Scanning " << nentries << " OS-skim events for 0-10% Z candidates...\n";

  for (Long64_t i = 0; i < nentries; ++i) {
    data->t1->GetEntry(i);

    // --- event-level selection (identical to data_skim.C OS loop) ---
    if (!(data->evtSel[1])) continue;
    if (!(data->evtSel[2])) continue;
    if (!(data->evtSel[3])) continue;
    if (std::abs(data->bestvtxZ) > 15) continue;
    if (!(data->trigHLT[6])) continue;

    int hiBin = data->getcentrality(0);
    double cent = hiBin / 2.0;
    if (!(cent >= kCentLoPct && cent < kCentHiPct)) continue;   // 0-10% only

    for (UInt_t j = 0; j < data->candSize; ++j) {
      if (data->mass[j] < data->masslowlimit || data->mass[j] > data->masshighlimit) continue;
      if (data->pTD1[j] < data->ptlowlimit) continue;
      if (data->pTD2[j] < data->ptlowlimit) continue;
      if (std::abs(data->EtaD1[j]) > 2.4) continue;
      if (std::abs(data->EtaD2[j]) > 2.4) continue;
      if (data->VtxProb[j] < 0.001) continue;
      if (std::abs(data->y[j]) > 2.4) continue;
      if (!(data->tightMuon1Cut(j, "POG") && data->tightMuon2Cut(j, "POG"))) continue;

      bool trig1 = data->trigMuon1->at(6).at(j);
      bool trig2 = data->trigMuon2->at(6).at(j);
      if (!(trig1 || trig2)) continue;

      if (data->chargeD1[j] == data->chargeD2[j]) continue;   // opposite-sign

      float aco = 1 - TMath::Abs(TMath::ACos(TMath::Cos(data->PhiD1[j] - data->PhiD2[j]))) / TMath::Pi();
      bool passAco0 = !(data->pT[j] < 1.25 && aco < 0.001);   // nominal aco gate
      if (!passAco0) continue;

      TLorentzVector m1, m2;
      m1.SetPtEtaPhiM(data->pTD1[j], data->EtaD1[j], data->PhiD1[j], kMuMass);
      m2.SetPtEtaPhiM(data->pTD2[j], data->EtaD2[j], data->PhiD2[j], kMuMass);
      double massLV = (m1 + m2).M();

      Cand c;
      c.dm   = std::abs(data->mass[j] - kZpdg);
      c.mass = data->mass[j];
      c.massLV = massLV;
      c.run = RunNb; c.ls = LSNb; c.evt = EventNb;
      c.entry = i; c.j = (int)j; c.hiBin = hiBin;
      c.pT = data->pT[j]; c.eta = data->eta[j]; c.phi = data->phi[j];
      c.y = data->y[j]; c.vtxProb = data->VtxProb[j];
      c.pTD1 = data->pTD1[j]; c.etaD1 = data->EtaD1[j]; c.phiD1 = data->PhiD1[j]; c.chD1 = data->chargeD1[j];
      c.pTD2 = data->pTD2[j]; c.etaD2 = data->EtaD2[j]; c.phiD2 = data->PhiD2[j]; c.chD2 = data->chargeD2[j];
      c.aco = aco;
      c.nPV = nPV; c.vx = bestvtxX; c.vy = bestvtxY; c.vz = data->bestvtxZ;
      c.hfP = data->HFsumETPlus; c.hfM = data->HFsumETMinus;
      c.zdcP = ZDCPlus; c.zdcM = ZDCMinus; c.ntrkoff = Ntrkoffline;
      cands.push_back(c);
    }
  }

  std::cout << "Found " << cands.size() << " selected OS candidates in 0-10%.\n\n";
  if (cands.empty()) return;

  std::sort(cands.begin(), cands.end(),
            [](const Cand &a, const Cand &b){ return a.dm < b.dm; });

  printf("==== %d candidates closest to PDG Z mass (%.4f GeV), 0-10%% centrality ====\n",
         std::min((int)cands.size(), kNReport), kZpdg);
  printf("%-5s %-10s %-7s %-12s  %-9s %-9s  %-7s %-6s %-7s\n",
         "rank","Run","LS","Event","mass","|m-MZ|","cent%","ptDi","y");
  for (int r = 0; r < std::min((int)cands.size(), kNReport); ++r) {
    const Cand &c = cands[r];
    printf("%-5d %-10u %-7u %-12u  %-9.4f %-9.4f  %-7.2f %-6.2f %-7.3f\n",
           r+1, c.run, c.ls, c.evt, c.mass, c.dm, c.hiBin/2.0, c.pT, c.y);
  }

  const Cand &b = cands[0];
  printf("\n================= BEST Z CANDIDATE (event-display seed) =================\n");
  printf("  Run number (RunNb)     : %u\n", b.run);
  printf("  Lumi section (LSNb)    : %u\n", b.ls);
  printf("  Event number (EventNb) : %u\n", b.evt);
  printf("  TTree entry / cand idx : %lld / %d   (file: OppositeSignSkim_HLTbit6_gt0Cands_v2)\n", b.entry, b.j);
  printf("  -----------------------------------------------------------------\n");
  printf("  Reco dimuon mass       : %.5f GeV   (|m - M_Z| = %.5f GeV)\n", b.mass, b.dm);
  printf("  Mass from mu 4-vectors : %.5f GeV   (cross-check, m_mu=%.6f)\n", b.massLV, kMuMass);
  printf("  Dimuon pT / eta / phi  : %.4f / %.4f / %.4f\n", b.pT, b.eta, b.phi);
  printf("  Dimuon rapidity y      : %.5f\n", b.y);
  printf("  Vertex prob            : %.5f\n", b.vtxProb);
  printf("  Acoplanarity           : %.6f\n", b.aco);
  printf("  -----------------------------------------------------------------\n");
  printf("  mu+/-  pT / eta / phi / charge:\n");
  printf("    muon1: %.4f / %+.4f / %+.4f / %+d\n", b.pTD1, b.etaD1, b.phiD1, b.chD1);
  printf("    muon2: %.4f / %+.4f / %+.4f / %+d\n", b.pTD2, b.etaD2, b.phiD2, b.chD2);
  printf("  -----------------------------------------------------------------\n");
  printf("  Centrality hiBin / pct : %d / %.2f%%\n", b.hiBin, b.hiBin/2.0);
  printf("  Primary vertex (x,y,z) : (%.4f, %.4f, %.4f) cm\n", b.vx, b.vy, b.vz);
  printf("  nPV                    : %d\n", b.nPV);
  printf("  HF sumET +/-           : %.2f / %.2f\n", b.hfP, b.hfM);
  printf("  ZDC +/-                : %.2f / %.2f\n", b.zdcP, b.zdcM);
  printf("  Ntrkoffline            : %d\n", b.ntrkoff);
  printf("========================================================================\n");

  data->f1->Close();
}

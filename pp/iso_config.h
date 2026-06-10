// =============================================================================
// pp/iso_config.h — PF relative-isolation cut: single source of truth.
// =============================================================================
// Shared by pp/data_skim.C and pp/signal_mc.C. By default the iso cut is
// effectively off (kRelIsoCut = 99 — every reasonable muon passes), and the
// per-muon check is commented out in both skim files. To actually apply
// isolation:
//
//   1. set kRelIsoCut to a physical value below (e.g. 0.15 for the standard
//      CMS tight-muon PF working point);
//   2. uncomment the iso check block in pp/data_skim.C and pp/signal_mc.C;
//   3. uncomment the anti-iso histogram declarations + fills + writes in
//      pp/data_skim.C (if you want the failing-iso category written out);
//   4. re-run stages 07 (data) and 08 (mc).
//
// The 4 iso input branches (Reco_mu_PFChIso/PFNeuIso/PFPhoIso/PFPUIso) are
// active in pp/SkimNew.h::ToggleBranches() and present in pp/ppmc.h so that
// uncommenting the cut works without any further branch wiring.
// =============================================================================
#pragma once

#include "TString.h"

#include <algorithm>

// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
// >>>   THE one place to change the PF relative-isolation threshold.      >>>
// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
constexpr double kRelIsoCut = 99;
// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

// Tag used in output filenames / directory names — kept for parity with the
// pp_iso_study layout. The migrated pipeline doesn't consume it (outputs go
// to PP_OUTPUT_DIR via paths.h), but it's here if you want to differentiate
// runs by iso threshold.
inline TString isoTag()
{
   return TString::Format("iso_%.2f", kRelIsoCut);
}

// Per-muon relative PF isolation.
//
// Computes (chargedHad + max(0, neutralHad + photon - 0.5 * PUIso)) / pt
// for the muon at index `i` in the fixed-size-array tree layout used by
// pp/SkimNew.h (data) and pp/ppmc.h (mc).
//
// Returns 999 (i.e. fails any sensible cut) on null inputs or non-positive
// pt — a defensive fallback that keeps callers branch-free.
inline double RelIsoPF(int i,
                       double pt,
                       const Float_t *muPFChIso,
                       const Float_t *muPFNeuIso,
                       const Float_t *muPFPhoIso,
                       const Float_t *muPFPUIso)
{
   if (!muPFChIso || !muPFNeuIso || !muPFPhoIso || !muPFPUIso) return 999.0;
   if (pt <= 0) return 999.0;
   const double neutralSum = muPFNeuIso[i] + muPFPhoIso[i] - 0.5 * muPFPUIso[i];
   const double isoAbs     = muPFChIso[i] + std::max(0.0, neutralSum);
   return isoAbs / pt;
}

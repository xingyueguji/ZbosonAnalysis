// =============================================================================
// pp/io_helpers.h — small shared helpers for stage 13/14/15 I/O.
// =============================================================================
// Three utilities reused across pp/{combine_contours,systematics,final_plots}.C:
//
//   openOrWarn(path, who)    — TFile::Open + zombie check, returns nullptr on
//                              failure with a [who] ERROR diagnostic.
//   getOrWarn<T>(f, key, who)— f->Get(key) with a [who] WARN if not found.
//   ensureParentDir(path)    — recursive mkdir of dirname(path); used before
//                              every SaveAs / TFile UPDATE so per-variant
//                              subdirs don't have to be pre-created.
//
// These are the same helpers that pp/chisquaretest.h defines inline in its
// `chi2helpers` namespace; duplicated here so the stage-13/14/15 files don't
// have to pull in the entire χ² scan engine just for three small functions.
// =============================================================================
#pragma once

#include "TFile.h"
#include "TString.h"
#include "TSystem.h"

#include <iostream>

namespace io_helpers
{
   inline TFile *openOrWarn(const TString &path, const char *who)
   {
      TFile *f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) {
         std::cerr << "[" << who << "] ERROR: cannot open " << path << std::endl;
         if (f) { f->Close(); delete f; }
         return nullptr;
      }
      return f;
   }

   template <typename T>
   inline T *getOrWarn(TFile *f, const TString &key, const char *who)
   {
      if (!f) return nullptr;
      T *obj = (T *)f->Get(key);
      if (!obj) {
         std::cerr << "[" << who << "] WARN: key '" << key
                   << "' not found in " << f->GetName() << std::endl;
      }
      return obj;
   }

   inline void ensureParentDir(const TString &path)
   {
      TString dir = gSystem->DirName(path.Data());
      if (dir.Length() > 0 && dir != ".") gSystem->mkdir(dir, kTRUE);
   }
}

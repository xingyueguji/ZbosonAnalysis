# common/

Shared helpers used by both the PbPb and pp sides of the analysis.

| File | Source | What it provides |
|---|---|---|
| `plotting_helper.h` | merged from `~/ZBoson_18` + `~/pp_18` | `plotting_helper` class: `areanormalize`, `areanormalize_TH1`, `luminormalize`, `compositeplot`, `savehistogram`, `fixnegativebin`, plus cross-section constants and the canonical 11-element bin index. |
| `CMS_lumi.h`, `CMS_lumi.C` | copied from `~/ZBoson_18` (identical to `~/pp_18`'s copy) | CMS lumi banner drawing. |
| `tdrStyle.C` | copied from `~/pp_18` | Free function `setTDRStyle()` — sets the CMS TDR ROOT style globally. Also `tdrGrid()` and `fixOverlay()` helpers. |
| `env.sh` | copied from `~/ZBoson_18` | One-line sourcing of the local ROOT install (`source ../root/bin/thisroot.sh`). |

## Notes on the merge

`plotting_helper.h` was meaningfully diverged between the two old folders, but
an audit of the call sites showed that **pp_18 only ever called
`areanormalize`** — the rest of pp_18's `plotting_helper.h` (the `compositeplot`
with `raw/eff/y/eta` save paths, the `Double_t` "centrality" array, the
commented-out `setTDRStyle`, etc.) was drift, not features.

The merged version is therefore the PbPb structure, with two minor pp tweaks:

1. `areanormalize` now takes `TH1*` (instead of `TH1D*`) and null-checks its
   input — borrowed from pp's version.
2. The `cenlowlimit` / `cenhighlimit` arrays are pp's `Double_t` form, which
   mixes centrality (0, 10, 20, 30, 100 %) and pT-slice values
   (6.5, 14.5, 26.5 GeV) — this is the canonical bin index used everywhere.

Other changes vs. the old PbPb copy:

- Removed `acoplot()` — never called from anywhere.
- Removed `setTDRStyle()` from the class — moved to `tdrStyle.C` as a free
  function (matches pp_18's pattern; the inline copy in PbPb's helper was a
  duplicate).
- Removed the `bool isEta` parameter from `compositeplot` — analysis is FA
  only (|η| < 2.4), and the `!isEta` branch was the only live one.
- Dropped heavy module includes (`MuonTnP.h`, `MCReweight.h`,
  `ptReweightSpectrum.h`) — not used by the helper itself. Consumers should
  include what they need.

## How consumers will use it

Once a stage is migrated under `pbpb/`, `pp/`, or `ratios/`, its macros should
do:

```cpp
#include "../common/plotting_helper.h"
#include "../common/CMS_lumi.C"   // for the impl
#include "../common/tdrStyle.C"   // for free setTDRStyle()
```

Calls that previously did `ovo->setTDRStyle()` become bare `setTDRStyle()`.
The class's surface for the remaining methods is unchanged (modulo dropping
`isEta` and `acoplot`).

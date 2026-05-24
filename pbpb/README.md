# pbpb/

PbPb side of the Z boson analysis. Was `~/ZBoson_18/`.

## File layout

| File | Migrated from | Role |
|---|---|---|
| `paths.h` | new | one place for all absolute paths used by pbpb/ stages |
| `MC_18.h` | `ZBoson_18/MC_18.h` | event reader, kinematic constants |
| `MuonTnP.h`, `tnp_weight.h` | `ZBoson_18/` | TnP scale factors |
| `MCReweight.h` | `ZBoson_18/` | vz / centrality reweighting |
| `ZEfficiency.h` | `ZBoson_18/` | efficiency utility |
| `ptReweightSpectrum.h` | `ZBoson_18/` | pT-spectrum reweighting |
| `header/` | `ZBoson_18/header/` | UCharVecVec ROOT dictionary (+ rebuild recipe) |
| `WeightsAndEfficiencies_Z2mummu/` | `ZBoson_18/` | 4 input ROOT weight tables |
| `efficiency.C` | `get_mc_eff.C` | walkthrough stage 01 |
| `backgrounds.C` | `get_all_bk_mc.C` | walkthrough stage 02 |
| `normalize.C` | `plot_normalize.C` | walkthrough stage 03 |
| `data_skim.C` | `get_data.C` | walkthrough stage 04 |
| `ss_background.C` | `get_ss_bk.C` | walkthrough stage 05 |
| `templates.C` | `get_all_bk_mc_template.C` | walkthrough stage 06 — table-driven rewrite |

## What was dropped

- **`get_fit_mc.C` and `get_fit.C`** — PbPb RooFit mass fits. User confirmed
  their outputs aren't read downstream; the χ² scan reads templates and data
  directly. Diagnostic-only macros, not migrated.
- **`fitting_helper.h`** — only used by the two fit macros above; dropped too
  (~1300 lines of dead RooFit wrappers).
- **`get_all_bk_mc_fake.C`** — writes `Fake_PbPb.root` / `Fake_FA_*` keys
  that nothing in `get_all_bk_mc_template.C` reads. Output unused, dropped.
- **`get_all_bk_mc_fak_test.C`** — debug/test variant of `_fake.C`, also unused.
- **`run_all.C`** — was nearly a stub (only called `plot_normalize(1..8)`);
  the walkthrough replaces it.
- **Sandbox macros**: `count_DecayID_gen.C`, `Draw_aco_plot.C`, `check_bk.C`,
  `newchisquaretest.C`, `reco_gen_fit.C`, `temp_changename.C`, `test.C`,
  `testfailedmatch.C`, `compare.C`, `plot_kine_per_cent.C`.

Old folder (`~/ZBoson_18`) untouched; everything above lives there if you
ever need it back.

## Path & include conventions

Every stage `#include "paths.h"` and refers to the constants in there
instead of inline path strings. Three constants:

- `PBPB_WEIGHTS_DIR` — `WeightsAndEfficiencies_Z2mummu/` (input weights)
- `PBPB_HEADER_DIR` — `header/` (UCharVecVec dictionary)
- `PBPB_OUTPUT_DIR` — `output/pbpb/rootfile/` (cross-stage outputs)

Stage outputs land under `~/Zanalysis/output/pbpb/rootfile/` so the input
directories stay clean. Each stage runs `gSystem->mkdir(..., kTRUE)` so the
output dirs are auto-created.

## Template factory (stage 06)

`templates.C` is the big rewrite. The old `get_all_bk_mc_template.C` had:

- a 26-way `int type` switch for input file paths
- a 3 × 26 switch for output filenames
- no presence check on input files (hence the `chisquaretest.h` nullptr-deref
  crash whenever a new systematic was added without the matching ratio file)

The new version replaces both switches with a single `Variant` table — one
row per variant, fields are `(name, input_path_format, per_centrality)`.
The function signature changed from `templates(int type, int version)` to
`templates(TString variant_name, int version)`, so call sites read like
`templates("PbPb_zoomin_nominal", 2)` instead of `templates(5, 2)`.

Input ratio files are now presence-checked. If a variant's ratio file is
missing, you get a clear error with the expected path instead of a
chisquaretest crash later in the pipeline. (The other half of that bug —
chisquaretest.h dereferencing a missing template — is fixed when pp/
migrates.)

The walkthrough's stage 06 loops over the canonical 9 PbPb + 8 pp variants
that match `config/pipeline.conf`. The full variant table includes a few
extras (non-zoomin coarse types, PbPb-vs-pp comparison "specials") that the
old `newchisquaretest{,pp}.C` also reads — left in for now, can be pruned
during pp/ migration if any turn out to be dead.

Same on-disk outputs as the old macro. File shrank 706 → 388 lines.

## Verification recipe

Same pattern as ratios/:

```bash
# Run one stage with the new code
bash ~/Zanalysis/walkthrough.sh 01    # produces output/pbpb/rootfile/mc_eff.root

# Compare against the old code's output
root -b -q -l <<'EOF'
TFile *a = TFile::Open("/Users/zhenghuang/ZBoson_18/rootfile/mc_eff.root");
TFile *b = TFile::Open("/Users/zhenghuang/Zanalysis/output/pbpb/rootfile/mc_eff.root");
// e.g. compare one TEfficiency
TEfficiency *ea = (TEfficiency*)a->Get("eff_0.0_10.0");
TEfficiency *eb = (TEfficiency*)b->Get("eff_0.0_10.0");
// ... diff binwise
EOF
```

If the new pipeline reproduces the old outputs bit-for-bit (or to numerical
noise), the migration is verified for that stage. The mechanical changes
(rename, paths.h) shouldn't change any number; the structural change in
`templates.C` should also be identical because the per-event filling code is
unchanged.

## Known follow-up cleanups

These are intentionally NOT done in the migration commits — they're separate
"clean up while we're here" opportunities:

- **`data_skim.C`**: `vzRW`, `spectrumRW`, `tnp` are instantiated but never
  called (data doesn't get MC reweighting). Safe to remove.
- **`normalize.C`** and **`ss_background.C`**: the 8 nearly-identical
  per-variant blocks can be collapsed into a loop over a variant struct,
  similar to what `templates.C` already does.
- **`templates.C`**: the `version 0` / `version 1` code paths are legacy
  (the user confirmed `version 2` is canonical). Could drop them and
  simplify the weight logic.
- **`fitting_helper.h`-like cleanups**: when migrating helpers used by
  `pp/`, check whether anything in `MC_18.h` / `tnp_weight.h` is now dead.

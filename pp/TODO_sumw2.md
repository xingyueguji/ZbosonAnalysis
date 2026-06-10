# pp/ migration — sumw2 fix checklist

Audit on 2026-05-24 found three files in `~/pp_18/` that create TH1s without
calling `TH1::SetDefaultSumw2()`. Fix these as part of the pp/ migration.

Place `TH1::SetDefaultSumw2();` at the very top of each migrated function,
BEFORE the first `new TH...` call.

## Files to patch during migration

- [x] **`ppmc.C` → `pp/signal_mc.C`** (migrated 2026-05-24)
  - 11 `new TH1D` calls (mass and phi histograms)
  - Fills with `FA_pTweight_2D` / `FA_pTweight_1D` (pT reweighting weights, ~1)
  - Bug impact: small error bias in central bins, ~10% in tail bins.
  - `TH1::SetDefaultSumw2()` is the first statement in `void signal_mc()`.

- [x] **`SkimNew.C` runner + `skimdata.C` → `pp/data_skim.C`** (migrated 2026-05-24)
  - 26 `new TH1D` calls
  - Fills with `1/efficiency` (can reach 1.5–3 in low-efficiency bins)
  - Bug impact: errors substantially wrong in low-efficiency regions.
  - `TH1::SetDefaultSumw2()` is the first statement in `void data_skim()`.

- [x] **`pTreweight.C` → `pp/reweight_1d.C`** (migrated 2026-05-24)
  - 1 `new TH`
  - Currently no weighted fills → no current bug, but added defensively.

- [x] **`pTreweight_mc.C` → `pp/reweight_1d_mc.C`** (migrated 2026-05-24)
  - 1 `new TH`
  - Same — defensive add.

- [x] **`pTreweight_2D.C` → `pp/reweight_2d.C`** (migrated 2026-05-24)
  - No `new TH1` (only Clone + Divide); SetDefaultSumw2 is a no-op here
    but kept for consistency across all four reweight scripts.

- [x] **`pTreweight_2D_mc.C` → `pp/reweight_2d_mc.C`** (migrated 2026-05-24)
  - Same as the 2D-data version.

## Verification

After patching:

```bash
# Sanity: verify SetDefaultSumw2 is before the first new TH in each migrated file
for f in pp/signal_mc.C pp/data_skim.C pp/reweight_1d.C pp/reweight_1d_mc.C; do
  def=$(grep -n SetDefaultSumw2 "$f" | head -1 | cut -d: -f1)
  th=$(grep -nE 'new TH[12]D?\b' "$f" | head -1 | cut -d: -f1)
  echo "$f: sumw2@$def first_th@$th"
done
```

Then re-run the chi-square scan with the patched pp pipeline and compare
contour widths against the old run. They should be slightly different
(narrower in low-eff regions) — that's the fix taking effect.

## Files OK as-is

- `pTreweight_2D.C`, `pTreweight_2D_mc.C` — no `new TH1`; only Get + Divide.
- `chisquaretest.h` — TH2D χ² maps populated via `SetBinContent`, not Fill.
  No sumw2 needed.

## Not yet verified (check during migration)

- `get_mass_range_sys.C`, `MeanfromHist.C`, `get_systematic_stack.C`,
  `fit.C`, `fit_HI.C` — none have `SetDefaultSumw2`, but may be diagnostic
  only (the PbPb mass fits turned out to be unused). Verify role before
  patching.

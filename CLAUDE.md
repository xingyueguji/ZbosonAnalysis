# CLAUDE.md — Zanalysis briefing

Repo facts every Claude session working here should know.
For the human-facing overview see [README.md](README.md). This file is the
quick-context briefing — what's not obvious from filenames or the README.

---

## 1. What this is

CMS Z boson mass + width measurement in pp and PbPb collisions. This repo
is a consolidation of three older directories (`~/ZBoson_18`, `~/bwgaus`,
`~/pp_18`) into one well-factored 15-stage pipeline.

The migration is **done** as of 2026-05-24 — every stage runs from this
repo. The old folders are kept untouched as reference / backup; if a path
literal points at `~/ZBoson_18`, `~/bwgaus`, or `~/pp_18` in any code under
this repo, it's almost certainly a static input file we haven't moved yet
(see §7 below), not a forgotten migration.

---

## 2. Pipeline structure

`walkthrough.sh` is the canonical entry point. **17 stages, all `[NEW]`.**
Templates and χ² each run in **two passes** (basis-then-zoomin, first-then-
final) because the zoomin templates depend on ratios that depend on a χ²
seed that depends on the basis templates:

```
   06 basis templates ──┐
                        ▼
                    10 χ² FIRST  (firsttime=1, basis only)
                        │  saves zoomin .txt scan ranges
                        ▼
                    11 ratios PbPb ─┐
                    12 ratios pp    │  refined ratio grids
                        ▼            │
   13 zoomin templates ◀┘            │
        │                            │
        ▼                            │
   14 χ² FINAL  (firsttime=0, basis + zoomin) ◀──┘
        │
        ▼
   15 contours → 16 systematics → 17 final plots
```

| # | Stage | Macro |
|---|---|---|
| 01 | PbPb MC efficiency | `pbpb/efficiency.C` |
| 02 | PbPb backgrounds (MC signal + W + ttbar) | `pbpb/backgrounds.C` |
| 03 | PbPb data skim + weights | `pbpb/data_skim.C` |
| 04 | PbPb same-sign background | `pbpb/ss_background.C` |
| 05 | PbPb normalize | `pbpb/normalize.C` (options 1..8) |
| **06** | **PbPb templates — basis (4 variants)** | `pbpb/templates.C` (PbPb, pp_bk, pp_nobk, pp_mass_range) |
| 07 | pp data skim | `pp/data_skim.C` |
| 08 | pp signal MC | `pp/signal_mc.C` |
| 09 | pp pT reweighting | `pp/reweight_{1d,1d_mc,2d,2d_mc}.C` |
| **10** | **χ² FIRST pass** (firsttime=1, seeds zoomin .txt) | `pp/run_chi2.C(1)` |
| 11 | PbPb ratio grid | `ratios/run_pbpb.C` |
| 12 | pp ratio grid | `ratios/run_pp.C` |
| **13** | **PbPb templates — zoomin (17 variants)** | `pbpb/templates.C` (9 PbPb_zoomin_* + 8 pp_zoomin_*) |
| **14** | **χ² FINAL pass** (firsttime=0, basis + zoomin) | `pp/run_chi2.C` |
| 15 | combine contours | `pp/combine_contours.C` |
| 16 | systematics | `pp/systematics.C` |
| 17 | final plots + theory overlay | `pp/final_plots.C` |

```bash
bash walkthrough.sh                  # list stages
bash walkthrough.sh --all            # run all 17 in order
bash walkthrough.sh 14               # run one by number
bash walkthrough.sh pbpb_efficiency  # run one by name
bash walkthrough.sh --converge       # two-pass run of 01-09 for pT reweighting
bash walkthrough.sh 13               # template stages 06 and 13 default to JOBS=8 (M4 Pro tuned)
JOBS=1 bash walkthrough.sh 13        # force serial; JOBS=12 to push harder
```

Stages 10–17 are NOT part of `--converge` — run them once the
pT-reweighting weights converge.

**Parallel template builds:** stages 06 (basis, 4 variants) and 13 (zoomin,
17 variants) dispatch variants in bounded-N parallelism — **default
`JOBS=8`**, tuned for an Apple M4 Pro. Override per-run with `JOBS=1`
(serial), `JOBS=12` (push harder), etc. The first variant builds
`templates_C.so` serially (to avoid ACLiC races); the rest run in
background, each logging to `output/pbpb/template_logs/<variant>.log`.

**About the two passes:** the χ² engine's constructor opens both the basis
template file AND the zoomin template file. On the cold first pass, zoomin
templates haven't been built yet; the constructor's `openOrWarn` returns
nullptr for them, the zoomin χ² loop skips via `if (!mc) continue;`, but
the coarse χ² runs from basis templates and `saveChi2Region` writes the
zoomin scan-range .txt files for stages 11/12 to consume.

---

## 3. Directory layout & path conventions

```
common/    shared helpers (CMS_lumi, tdrStyle, plotting_helper)
config/    pipeline.conf — bin definitions, systematic lists, Z physics constants
pbpb/      PbPb pipeline (was ZBoson_18, iso-cut code dropped)
   header/    MC_18.h, MuonTnP.h, MCReweight.h, ZEfficiency.h, ptReweightSpectrum.h
   paths.h    PBPB_OUTPUT_DIR + PBPB_PLOTS_DIR + a few input dirs
ratios/    BW⊗Gauss deformation ratios (was bwgaus)
   run_pbpb.C, run_pp.C, make_ratio.C, bwgauss.h
pp/        pp pipeline + final χ² / contours / plots (was pp_18, iso-cut dropped)
   paths.h        PP_OUTPUT_DIR, PP_PBPB_OUTPUT_DIR, PP_CHI2_DIR, PP_FINAL_DIR,
                  PP_COS_FIT_DIR, PP_THEORY_TXT
   io_helpers.h   openOrWarn, getOrWarn<T>, ensureParentDir
   iso_config.h   kRelIsoCut + RelIsoPF() — see §10
output/    all generated .root and plot files (gitignored)
   pbpb/rootfile/...           stages 01-06 + 13
   pbpb/plots/composite/...    stage 05 composite PDFs (per-variant subdirs)
   pp/rootfile/...             stages 07-08
   ratios/zoomin/, ratios/zoomin_pp/   stages 11-12
   pp/chi2/...                 stages 10 + 14 outputs
   pp/chi2/zoomin/version_X/   scan-range .txt seeds (saveChi2Region writes; ratios stages read)
   pp/final/...                stages 15-17 outputs
```

**Every stage uses path constants** — `PBPB_OUTPUT_DIR`, `PP_OUTPUT_DIR`,
`PP_CHI2_DIR`, `PP_FINAL_DIR`. **Never** hard-code `/Users/zhenghuang/...`
in a new macro. If a path constant doesn't yet exist for what you need, add
it to the relevant `paths.h`.

---

## 4. Coding conventions

- **ACLiC build**: every `.C` file is compiled via ROOT's `+` operator, not
  interpreted. `walkthrough.sh`'s `run_root` helper does `root -b -q -l "$dir/$macro+"`.
  This means **every ROOT type used needs an explicit `#include`** — don't
  rely on the CINT auto-namespace. Headers commonly needed: `TFile.h`,
  `TCanvas.h`, `TPad.h`, `TH1D.h`, `TH2D.h`, `TGraph.h`, `TGraphErrors.h`,
  `TBox.h`, `TLine.h`, `TPaveText.h`, `TLatex.h`, `TLegend.h`, `TMarker.h`,
  `TStyle.h`, `TMath.h`, `TSystem.h`, `TString.h`, `TVector2.h`, `TVectorD.h`,
  `TEllipse.h`, `TSpline.h`, `TError.h`.

- **Entry-point name matches filename** — ACLiC's auto-call invokes a
  function with the same name as the .C file (modulo extension). E.g.
  `pp/run_chi2.C` defines `void run_chi2(...)`. When folding multiple
  originals into one file (like stage 14 / stage 15), add a driver wrapper
  with the file's name that calls each.

- **File I/O presence-check pattern** — use `io_helpers::openOrWarn` for
  every `TFile::Open`, and `io_helpers::getOrWarn<T>(f, key, who)` for
  every `f->Get(key)`. A missing file/key should print a clear diagnostic
  and let the code skip that variant — never nullptr-deref. Outputs
  (`SaveAs`, `TFile UPDATE/RECREATE`) should be preceded by
  `io_helpers::ensureParentDir(path)` so per-variant subdirs auto-create.

- **`Form()` returns `const char *`** — `Form("./foo/%i.png", i)` does NOT
  compose with `PP_FINAL_DIR + ...`. Use `PP_FINAL_DIR + Form("foo/%i.png", i)`
  instead (TString + const char* = TString).

- **`TH1::SetDefaultSumw2()` at the top of every `void <stage>()` entry**
  before the first `new TH...` call. The pp originals had three files with
  sumw2 gaps (`ppmc.C`, `SkimNew.C`, `pTreweight{,_mc}.C`); migrations
  fixed all three. Keep this discipline for any new histograms.

- **Helpers `mkdir` their own output dir.** When you write a helper that
  takes an `out_dir` (or `out_path`) parameter and calls `SaveAs` / opens a
  `TFile UPDATE`, do the `gSystem->mkdir(out_dir, kTRUE)` (or
  `io_helpers::ensureParentDir(path)`) *inside* the helper, not at every
  call site. The `compositeplot()` in `common/plotting_helper.h` and the
  `chi2helpers::ensureParentDir` calls inside `pp/chisquaretest.h` follow
  this. Saves callers from per-call mkdir boilerplate and makes "did we
  remember to create the dir" a one-place audit.

- **First-pass safety guards.** The χ² engine's `plottingandformatting{,pp}`
  in `pp/chisquaretest.h` checks `const bool has_zoomin = (mcfile_zoomin != nullptr);`
  at the top and skips the zoom-in pad / best-template write / zoom-in
  `SaveAs` when no zoom-in templates are loaded (cold start, stage 10 with
  `firsttime=1`). Per-bin `dMass/dWidth` extraction falls back to the
  coarse min in that mode. **If you add new code that touches zoom-in
  histograms or templates, gate it on `has_zoomin`** — otherwise stage 10
  will segfault on a fresh checkout. Belt-and-suspenders: the
  `if (type == 1 ... && h_mc_signal_*_zoomin_not_rebinned[idx])` checks
  defend against per-variant template gaps.

- **Edit on `master` directly** — for this repo specifically, work happens
  on master. Don't migrate changes into worktrees the harness creates.

---

## 5. Dead-code policies (don't reintroduce)

- **FA-only (|η| < 2.4)**. The earlier barrel-only (|η| < 1.0) pass is
  retired. Any `bool isEta` parameter, `if (isEta)` branch, `*eta*` save
  path, or eta-cut < 1.0 constant is dead — drop, don't preserve "just in
  case".

- **No isolation cuts**. The iso-cut leg (`pp_with_iso*`, `*antiiso*`,
  `*iso*.root`, `compare_pp_iso_chi2*`) moved to a separate codebase.
  Anything iso-related in this analysis is legacy and stays out.

- **Mass fits are diagnostic only, not in the pipeline**. The PbPb side
  (`get_fit.C`, `get_fit_mc.C`, `fitting_helper.h` in `~/ZBoson_18`) and
  the pp side (`fit.C`, `fit_HI.C` in `~/pp_18`) run RooFit BW⊗CB fits,
  but nothing downstream reads their outputs. The χ² scan reads templates
  + data directly. Deliberately not migrated.

- **Phi-flatten cosine fits** are inputs only — produced by some unmigrated
  `~/pp_18/` macro, consumed via `PP_COS_FIT_DIR` constant. See §7.

---

## 6. Systematic variant lists

PbPb and pp maintain **separate** lists (different counts, different
names). They're aligned only at the pp-minus-PbPb difference step (stage
14's `getdiffplot` / stage 13's `DrawEllipsesComparison`).

- **PbPb (9)**: `Nominal`, `nominal_nobk`, `Acoup`, `Acodown`, `HFup`,
  `HFdown`, `tnpU`, `tnpD`, `massrange`
- **pp (8)**: `Nominal`, `Nominal_1DpT`, `Nominal_nobk`,
  `Nominal_mass_range`, `Acoup`, `Acodown`, `TnPU`, `TnpD`

Canonical source: [config/pipeline.conf](config/pipeline.conf).

Variant `type` indices used throughout `pp/chisquaretest.h`, `pp/run_chi2.C`,
`pp/combine_contours.C`, etc.:

| type | PbPb | pp |
|---|---|---|
| 1 | Nominal | Nominal |
| 2 | tnpU | tnpU |
| 3 | tnpD | tnpD |
| 4 | Acoup | Acoup |
| 5 | Acodown | Acodown |
| 6 | nominal_no_bk | Nominal_no_bk |
| 7 | massrange | mass_range |
| 8 | HF_up | 1D_pT |
| 9 | HF_down | (n/a) |

Adding a new variant: edit `config/pipeline.conf`, edit the `switch (type)`
ladders in the chi2 / contour / systematic code, ensure `pbpb/templates.C`
writes the matching `template_FA_<variant>_*` keys, ensure
`pbpb/normalize.C` writes the matching `FA_<variant>.root`, ensure the
ratios stage writes the matching `<side>_FA_<variant>_*.root`.

---

## 7. External inputs (under `~/ROOTFILES/` and old folders)

### Active ntuples — `~/ROOTFILES/` (as of 2026-05-21)
- `combined_pp_data_May_21.root` — pp data, consumed by `pp/data_skim.C`
  (stage 07). Path lives in `pp/SkimNew.h::SkimNew()`. `Reco_QQ_*` arrays
  sized [7]; includes 4 PF iso branches (`Reco_mu_PF{Ch,Neu,Pho,PU}Iso`)
  which are read in by default — see §10.
- `combined_pp_MC_May_21.root` — pp signal MC, consumed by
  `pp/signal_mc.C` (stage 08). Path in `pp/ppmc.h::ppmc()`. `Reco_QQ_*`
  arrays sized [4]; `Gen_mu_charge` / `Gen_mu_whichRec` sized [10]; same
  4 iso branches.
- PbPb data + MC ntuples — paths in `pbpb/MC_18.h` (untouched from
  original).

### Static-input references to old folders (4 remaining)

These are **inputs**, not unmigrated code:

1. **`~/bwgaus/raw_*.root`, `pp_raw_*.root`, `PbPb_pp_*` files** — input to
   `pbpb/templates.C` for non-zoomin variants. Producing macros never
   migrated (separate BW⊗gaus fitter).

2. **`~/pp_18/cos_fit_save/data.root`** (via `PP_COS_FIT_DIR`) — cosine
   modulation fit, read by `pbpb/data_skim.C` to phi-flatten the mass
   peak. Producing macro never migrated.

3. **`~/pp_18/dM-dsigma.txt`** (via `PP_THEORY_TXT`) — theory predictions
   for stage 17 overlay. Static text file, not pipeline-generated.

4. **`~/pp_18/zoomin/version_X/`** — historical zoom-range seed files. The
   active pipeline now reads from `PP_CHI2_DIR + "zoomin/version_X/"`
   (which stage 10 / 14 writes); the pp_18 copies were seeded over to
   bootstrap the iteration loop. **Stage 10 (χ² first pass) regenerates
   these for any version it runs**, so a fresh run on a new machine just
   needs the empty `version_X/` dir to exist.

If you ever need to make the repo self-contained, items 1–3 are the
remaining surface area to migrate.

---

## 8. Where the helpers live

- `pp/chisquaretest.h` — χ² scan engine (PbPb + pp), `chi2helpers`
  namespace inside has its own copies of openOrWarn/getOrWarn.
- `pp/io_helpers.h` — same helpers in `io_helpers::` namespace, used by
  stages 13/14/15.
- `common/plotting_helper.h` — `plotting_helper` base class with
  `areanormalize`, centrality limit arrays (`cenlowlimit`, `cenhighlimit`).
- `common/CMS_lumi.{C,h}` — CMS publication-style canvas labels.
- `common/tdrStyle.C` — CMS TDR style.

When ACLiC-compiling, **include explicit ROOT headers BEFORE `tdrStyle.C`**
(it references `gPad` and similar globals that need to be in scope first).

---

## 9. First-time setup on a fresh checkout

```bash
# Ensure output dirs exist for any version you'll run:
mkdir -p $HOME/Zanalysis/output/{pbpb,pp,ratios}/{rootfile,}
mkdir -p $HOME/Zanalysis/output/pp/{chi2,final}/
mkdir -p $HOME/Zanalysis/output/ratios/zoomin/{version_0,version_1,version_2}/
mkdir -p $HOME/Zanalysis/output/ratios/zoomin_pp/{version_0,version_1,version_2}/

# If your zoom-range bootstraps live in ~/pp_18/zoomin/, seed:
cp -R $HOME/pp_18/zoomin/version_2/ \
      $HOME/Zanalysis/output/pp/chi2/zoomin/version_2/
```

Then `bash walkthrough.sh --converge` for the first two-pass run, then
`bash walkthrough.sh --all` (or specific stages) for the full chain.

---

## 10. Isolation cut (optional)

Off by default. The new pp ntuples carry the 4 PF iso branches
(`Reco_mu_PF{Ch,Neu,Pho,PU}Iso`); the pipeline reads them into memory but
does NOT apply any cut. Everything you'd flip to enable the cut sits in
**three places**, all wired through `pp/iso_config.h`:

### Single source of truth — `pp/iso_config.h`
- `constexpr double kRelIsoCut = 99;` — the threshold. `99` is the sentinel
  "effectively off" value (every reasonable muon passes). Set to a physical
  value like `0.15` to actually apply the cut.
- `RelIsoPF(i, pt, muPF{Ch,Neu,Pho,PU}Iso)` — the per-muon helper. Returns
  `(chargedHad + max(0, neutralHad + photon − 0.5·PUIso)) / pT`, or `999`
  on null/non-positive inputs (defensive sentinel: a muon with bad data
  fails any sensible cut).
- `isoTag()` — `"iso_%.2f"` filename suffix, kept for parity with the
  original iso-study layout. The migrated pipeline does NOT consume it
  (outputs go to `PP_OUTPUT_DIR` via `paths.h`).

### Two skim files have commented-out hooks
- **`pp/data_skim.C`** (stage 07): three blocks marked `// ----`:
  1. Three anti-iso histogram declarations (`*_antiiso`, `*_without_eff`,
     `*_antiiso_without_eff`)
  2. The iso-check block setting `bool passisolation` based on
     `RelIsoPF(...) >= kRelIsoCut` for both muons
  3. The anti-iso fill block (splits the nominal category into iso-passing
     and iso-failing populations, with and without efficiency)
  4. Three matching `Write("", 2)` calls
- **`pp/signal_mc.C`** (stage 08): one block. `continue;` drops failing-iso
  events. No anti-iso companion histograms (kept minimal by user
  preference — add them by analogy with `pp/data_skim.C` if needed).

### To enable
1. Edit `pp/iso_config.h` → set `kRelIsoCut` to your threshold.
2. Uncomment the iso-cut block + anti-iso declarations / fills / writes in
   `pp/data_skim.C`.
3. Uncomment the iso-cut block in `pp/signal_mc.C`.
4. `bash walkthrough.sh 07` then `08` (then re-run downstream as needed).

The 4 iso branches are **active in `SkimNew.h::ToggleBranches()` by
default** — uncommenting the cut alone is sufficient, no branch wiring
needed. Cost while disabled: one extra read per event per muon. Negligible.

### Don't take from the iso-study repo (~/pp_iso_study/)
The original iso study (`pp_with_iso.{h,C}`, `newppmc.h`, etc.) was a
stripped-down test that **dropped** 1D pT reweighting, all systematic
variant fills, run-period histograms, phi-flatten cos-fit handling, and
pointed at a different ratio file (`./pTratio/pT_ratio_iso_X.root`, key
`FA_2D_ratio_data_iso`). **None of that landed in Zanalysis.** The
canonical pT-ratio chain (`PP_PBPB_OUTPUT_DIR + "pT_file.root"` / `"mc_pTratio.root"`,
keys `FA_ratio_fit` / `FA_2D_ratio_{data,mc}`) is preserved. If you ever
look at `~/pp_iso_study/`, treat it as reference for the iso cut shape
ONLY; don't copy its reweighting code.

---

## 11. Verified state (snapshot)

As of 2026-05-24:

- **Pipeline migration:** complete. All 17 stages are `[NEW]` in
  `walkthrough.sh`. No code on the active path still lives in
  `~/ZBoson_18/`, `~/bwgaus/`, or `~/pp_18/` (only the 4 static-input
  references in §7).
- **Compile:** every `.C` file under `pbpb/`, `pp/`, `ratios/` builds
  cleanly via ACLiC with only unused-parameter warnings preserved from
  the original API shapes.
- **Stage 10 smoke-tested:** `bash walkthrough.sh 10` with all variants
  uncommented in `run_chi2.C` ran to completion (~10 min on M4 Pro,
  parallelized template steps faster). Produced **328 zoomin .txt
  seed files** under `output/pp/chi2/zoomin/version_2/`. The
  `has_zoomin` guard works as designed — no segfault from missing
  zoomin templates.
- **Stages 11 → 17 not yet smoke-tested end-to-end** after the recent
  ntuple swap. If you hit an issue, the first thing to check is whether
  the new array sizes / iso branches in `SkimNew.h` / `ppmc.h` match what
  the downstream code expects (they shouldn't — downstream only reads
  histogram keys, not branches — but worth a sanity check).
- **Parallelism:** stages 06 and 13 default to `JOBS=8` (tuned for an
  Apple M4 Pro). Override with `JOBS=N` env var on the command line.


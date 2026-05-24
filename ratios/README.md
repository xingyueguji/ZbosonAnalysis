# ratios/

Pre-computed grids of Breit-Wigner mass-deformation ratios used by the final
χ² scan to refine the (Δm, Δσ) measurement.

## File layout

| New file | Migrated from | Notes |
|---|---|---|
| `bwgauss.h` | `~/bwgaus/pesudoex.h` | class `pesudoex` → `bwgauss`; dead `/* … */` blocks dropped |
| `make_ratio.C` | `~/bwgaus/createratio.C` | function `createratio` → `make_ratio`; also hosts `read_bounds` (lifted from the runners) |
| `run_pbpb.C` | `~/bwgaus/run_ratio_zoomed_in.C` | abs paths; uses `read_bounds` from make_ratio.C |
| `run_pp.C` | `~/bwgaus/run_ratio_zoomed_in_pp.C` | abs paths; uses `read_bounds` from make_ratio.C |

The non-canonical files (`run_ratio.C`, `createpedagogical.C`,
`drawpedagogical.C`, `doexperiment.C`, `getratiooverlap.C`) were not migrated
— they look like sandbox / pedagogical scripts. Pull them in if you confirm
any are needed.

## How to run

The walkthrough wires these up as stages 12 and 13:

```bash
bash ~/Zanalysis/walkthrough.sh 12     # PbPb ratio grid
bash ~/Zanalysis/walkthrough.sh 13     # pp ratio grid
```

Both stages call into the new ratios/ files. Outputs land under
`~/Zanalysis/output/ratios/zoomin/version_X/` (PbPb) and
`~/Zanalysis/output/ratios/zoomin_pp/version_X/` (pp).

## Verification recipe

The migration preserves behavior exactly — outputs should be identical to
what `~/bwgaus/run_ratio_zoomed_in[_pp].C` produced. To verify:

```bash
# 1. Run the OLD scripts (writes to ~/bwgaus/zoomin{,_pp}/version_2/)
cd ~/bwgaus && root -b -q -l 'run_ratio_zoomed_in.C(2)'
cd ~/bwgaus && root -b -q -l 'run_ratio_zoomed_in_pp.C(2)'

# 2. Run the NEW scripts (writes to ~/Zanalysis/output/ratios/...)
bash ~/Zanalysis/walkthrough.sh 12
bash ~/Zanalysis/walkthrough.sh 13

# 3. Diff one output file end-to-end (ROOT's tree-of-objects comparison)
root -b -q -l <<'EOF'
TFile *a = TFile::Open("~/bwgaus/zoomin/version_2/PbPb_FA_nominal_0.0_10.0.root");
TFile *b = TFile::Open("~/Zanalysis/output/ratios/zoomin/version_2/PbPb_FA_nominal_0.0_10.0.root");
// Compare the first ratio TF1 in each
TF1 *fa = (TF1*)a->Get("Compare_shift_0_smear_0");
TF1 *fb = (TF1*)b->Get("Compare_shift_0_smear_0");
double diff = 0;
for (double x = 60; x < 120; x += 0.1) diff += std::fabs(fa->Eval(x) - fb->Eval(x));
std::cout << "Total |Δ| over [60,120] = " << diff << std::endl;
EOF
```

A total `|Δ|` of zero (or numerically tiny, e.g. < 1e-10) confirms the
migration preserved behavior. Repeat for a few other (variant, bin) pairs
if you want broader coverage.

## Variant-name spelling

The runners use lowercase variant names with underscores
(`nominal_no_bk_sub`, `nominal_range`, `HF_up`, `1D_pT`, `tnpU`, ...). The
canonical lists in `config/pipeline.conf` use mixed case
(`Nominal_nobk`, `massrange`, `HFup`, `Nominal_1DpT`, `tnpU`, ...). The
case/spelling drift will be unified during the `pp/` migration; until then,
the names in the runners must stay as-is because they're used verbatim to
look up `pp_18/zoomin/version_X/*.txt` filenames.

## Prune candidates for a future cleanup

`bwgauss.h` still carries machinery that the current pipeline doesn't use:

- `dofftconvolution`, `findMaxValue`, `findFWHM`, `ComputeMeanNumerical`,
  `ComputeStdDevNumerical` — only referenced by the now-disabled `/* … */`
  blocks inside `plotPdf`. Active `plotPdf` and `plotpedplot` write the
  ratio TF1 to disk and don't call any of these.
- `plotpedplot` itself — only used by `createpedagogical.C` (not migrated).
- The default constructor (no-args) and the Gauss-related members
  (`bwgausmean`, `bwgaussig`, `bwGaus`, `Gausmean`, `Gaussigma`, `Gaus`,
  `GausGaus`, `BWGaus`) — the active 4-arg constructor doesn't touch them,
  and `createratio.C` only ever calls the 4-arg form.

A follow-up commit could drop all of the above and shrink `bwgauss.h` from
~230 lines to ~80 without touching behavior. Holding off so the migration
itself stays minimal-change.

# closure/ — standalone closure study (not part of the 17-stage pipeline)

Redo of the iso-study closure test (`~/pp_iso_study/closure_test_PbPb_template.C`),
rebuilt on the canonical Zanalysis inputs. Nothing here modifies pipeline code
or outputs; everything lands under `output/closure/`.

## The two closure tests

1. **PbPb template → pp MC** — fit the full-chain pp MC inclusive mass
   spectrum ("v1 nominal": main + off-shell samples, weight =
   `Gen_weight × xsec/sumW × 2D pT-y reweight × 1/eff`) with the inclusive
   (0–100%) PbPb template grid. Closure expectation: best fit at (0, 0).
2. **PbPb inclusive template → PbPb binned in centrality** — fit the PbPb MC
   signal spectra `FA_nominal_0..3` (cent 0–10 / 10–20 / 20–30 / 30–100%),
   plus `FA_nominal_4` (0–100%) as a self-fit sanity check, with the same
   inclusive template. Any non-zero best fit measures the centrality
   dependence of the shape / efficiency the inclusive template ignores.

## Scan grid

41 × 41 points, mass shift and smear both in **[−0.100, +0.100] GeV** →
step exactly **5 MeV**, with **(0, 0) an exact grid point** (index 20, 20).
This is deliberately different from the pipeline's 42-point grids, which are
centered on the measured best fit, not on zero.

## Branch conventions (the FSR trap)

- Reco mass: `Reco_QQ_4mom->M()` — correct at reco level.
- `Gen_QQ_4mom` is the **pre-FSR resonance** (see `pp/signal_mc.C:253-256`);
  the post-FSR gen mass must be rebuilt from the two gen daughter muons
  (`MC_18::Calc_Z_gen` on the PbPb side). The template build evaluates the
  BW deformation ratio at the post-FSR gen mass. The main/off-shell sample
  partition in `make_pp_mc_v1.C` intentionally uses the pre-FSR mass because
  the samples were sliced on it at generation.

## Files / run order

| # | macro | output (under `output/closure/`) |
|---|---|---|
| 1 | `make_closure_ratio.C` | `ratio_zero_centered.root` (41×41 `Compare_shift_i_smear_j` TF1s) |
| 2 | `build_closure_template.C` | `template_PbPb_closure.root` (`template_FA_nominal_i_j_4`) |
| 3 | `make_pp_mc_v1.C` | `pp_mc_v1.root` (`h_v1_nominal`) |
| 4 | `closure_fits.C` | `chi2/chi2_<tag>.{png,root}`, `chi2/overlay_<tag>.png`, `closure_results.txt` |
| 5 | `closure_summary.C` | `chi2/closure_summary.{png,root}` (TGraphErrors of all best-fit points) |

```bash
bash closure/run_closure.sh        # all four stages (logs → output/closure/logs/)
bash closure/run_closure.sh 4      # rerun just the fits
```

Stages 1 and 3 are independent; 2 needs 1; 4 needs 2 + 3. Stage 2 also needs
the pipeline outputs `mc_eff.root` (stage 01) and stage 4 reads
`mc_signal.root` (stage 02); stage 3 needs `mc_pTratio.root` (stages 08/09).

## χ² machinery

Same as the base script: both sides area-normalized (`Integral("width")`),
`Rebin(4)` → 2 GeV bins, per-bin χ² with combined errors, no backgrounds
(pure MC vs template). Added on top: the Δχ² = 2.3 uncertainty walk from
`pp_chi2_scan.C` and a target-vs-best-fit overlay with ratio pad.

Note: `build_closure_template.C` includes the RooFit headers before
`../pbpb/MC_18.h` — MC_18.h uses RooFormulaVar without including RooFit
itself, and a fresh ACLiC build fails otherwise.

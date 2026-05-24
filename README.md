# Zanalysis

Z boson mass / width measurement in pp and PbPb collisions.

This repo consolidates and cleans up three older directories:

| Old folder           | New home              | Role                                                                |
|----------------------|-----------------------|---------------------------------------------------------------------|
| `~/ZBoson_18`        | `pbpb/`               | PbPb data + MC: skim, efficiency, backgrounds, templates, fits      |
| `~/bwgaus`           | `ratios/`             | Breit-Wigner ⊗ Gaussian template deformation ratios (Δm, Δσ grids)  |
| `~/pp_18`            | `pp/`                 | pp data + final χ² scan, contours, systematics, plots               |

Migration is in progress — see [walkthrough.sh](walkthrough.sh) for current status
of each stage (`[OLD]` = still runs from old folder, `[NEW]` = migrated).

## Mental model

```
   pbpb/  ──── PbPb templates (mc_signal.root) ────┐
                                                   │
   ratios/ ─── (Δm, Δσ) grids of BW⊗Gauss ratios ──┤──> pp/  final χ² scan
                                                   │      → contours
   pp/    ──── pp data + MC skim + fit ────────────┘      → systematics
                                                          → final plots
```

The PbPb side produces nominal mass templates per centrality bin. The `ratios/`
stage pre-computes a 2D grid of multiplicative deformation ratios (one per
trial mass shift Δm and width smearing Δσ). The pp side runs a χ² scan that
multiplies each template by each grid point, finds the best (Δm, Δσ) for both
collision systems, and produces final contour plots with systematics.

## How to run

```bash
bash walkthrough.sh           # show the pipeline as a guided list
bash walkthrough.sh --all     # run every stage in order (long)
bash walkthrough.sh pbpb_efficiency   # run one stage by name
```

`walkthrough.sh` is the canonical entry point. Each stage is one shell
function with a comment describing what it does, its inputs, and its outputs.

## Directory layout

```
common/    shared helpers (CMS_lumi, plotting, tdrStyle, env.sh)
config/    pipeline.conf — paths, bin definitions, systematic list
pbpb/      PbPb pipeline (was ZBoson_18, iso-cut code dropped)
ratios/    BW⊗Gauss deformation ratios (was bwgaus)
pp/        pp pipeline + final χ² / contours / plots (was pp_18, iso-cut dropped)
output/    all generated .root and plot files land here (gitignored)
```

## Migration status

See the `[OLD]` / `[NEW]` markers in `walkthrough.sh`. Old folders are
left untouched until everything is verified.

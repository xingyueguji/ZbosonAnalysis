#!/usr/bin/env python3
# =============================================================================
# MakeZpeakDataPbPbVsPP.py
# -----------------------------------------------------------------------------
# Illustrative Z-peak shape comparison: PbPb data vs pp data, inclusive
# centrality (0-100%). Same packages / CMS style as MakeResultPlotsContourZheng.ipynb,
# but reads the already-produced FA mass histograms straight from the pipeline
# ROOT outputs with uproot (the notebook kernel has no PyROOT).
#
#   PbPb data : output/pbpb/rootfile/data_file.root  ->  FA_nominal_4   (0-100%)
#   pp   data : output/pp/rootfile/data_file.root    ->  FA_nominal_inclusive
#
# Each distribution is peak-normalised to 1.0 (shape comparison only).
# Saves Plot_Zpeak_Data_PbPb_vs_pp.{pdf,png} next to this script.
#
#   /Users/zhenghuang/rootenv/bin/python3 MakeZpeakDataPbPbVsPP.py
# =============================================================================

import os
import numpy as np
import uproot
import matplotlib.pyplot as plt
import mplhep as hep

# ---- CMS plot style (identical to the contour notebook) ---------------------
style = hep.style.CMS
style["font.size"] = 16
plt.style.use(style)

HERE = os.path.dirname(os.path.abspath(__file__))

PBPB_FILE = os.path.join(HERE, "output/pbpb/rootfile/data_file.root")
PP_FILE   = os.path.join(HERE, "output/pp/rootfile/data_file.root")
PBPB_KEY  = "FA_nominal_4"           # inclusive 0-100% centrality
PP_KEY    = "FA_nominal_inclusive"   # inclusive pp


def load_peak_normalised(path, key):
    """Return (centers, values, errors) with the peak bin scaled to 1.0."""
    h = uproot.open(path)[key]
    values, edges = h.to_numpy()
    errors = np.sqrt(h.variances())          # sumw2 stored by the pipeline
    centers = 0.5 * (edges[:-1] + edges[1:])
    peak = values.max()
    return centers, values / peak, errors / peak


x_pbpb, y_pbpb, e_pbpb = load_peak_normalised(PBPB_FILE, PBPB_KEY)
x_pp,   y_pp,   e_pp   = load_peak_normalised(PP_FILE,   PP_KEY)

# ---- draw -------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 7))

# pp data (blue circles) and PbPb data (red squares).
ax.errorbar(x_pp, y_pp, yerr=e_pp, fmt='o-', color='#5790fc', markersize=4.5,
            linewidth=1.1, elinewidth=1.1, capsize=0, label='pp data')
ax.errorbar(x_pbpb, y_pbpb, yerr=e_pbpb, fmt='s-', color='#e42536', markersize=4.5,
            linewidth=1.1, elinewidth=1.1, capsize=0, label='PbPb data')

# CMS header + lumi line.
hep.cms.label('Preliminary', data=True, loc=0, rlabel='', ax=ax, fontsize=18)
hep.cms.lumitext('PbPb 1.8 nb$^{-1}$ (5.02 TeV), pp (13 TeV scaled to 5.02 TeV)', ax=ax, fontsize=13)

# Axes.
ax.set_xlim(75, 105)
ax.set_ylim(0, 1.18)
ax.set_xlabel(r'$m_{\mu^{+}\mu^{-}}$ (GeV)')
ax.set_ylabel('Events / (0.5 GeV)')

# Right-hand annotation block, matching the reference figure.
ax.text(0.97, 0.90, 'Z peak', transform=ax.transAxes, ha='right', fontsize=18, fontweight='bold')
ax.text(0.97, 0.83, 'Centrality: 0-100%', transform=ax.transAxes, ha='right', fontsize=15)
ax.text(0.97, 0.77, r'$p^{\mu}_{T} > 20$ GeV', transform=ax.transAxes, ha='right', fontsize=15)
ax.text(0.97, 0.71, r'$|\eta^{\mu}| < 2.4$', transform=ax.transAxes, ha='right', fontsize=15)

# Legend on the upper-left, frameless to match the house style.
ax.legend(loc='upper left', frameon=False, fontsize=15)

fig.tight_layout()

for ext in ('pdf', 'png'):
    out = os.path.join(HERE, f'Plot_Zpeak_Data_PbPb_vs_pp.{ext}')
    fig.savefig(out, bbox_inches='tight', dpi=200)
    print('wrote', out)

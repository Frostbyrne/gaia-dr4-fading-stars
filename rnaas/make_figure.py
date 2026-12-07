"""RNAAS figure: (a) Gaia DR4 G/BP/RP light curve of 728670102601913728; (b) A_BP/A_RP of the 76 events."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SID = 728670102601913728
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE = "#2a78d6", "#eb6834"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})

lc = pd.read_parquet("data/all/lc_6.parquet"); g = lc[lc.source_id == SID]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.7, 1]})
for band, col, zp, mk, lab in (("g", INK, 25.69, "o", "G"), ("bp", BLUE, 25.34, "s", "BP"), ("rp", ORANGE, 24.76, "^", "RP")):
    f = g[band + "_flux"].to_numpy(float); t = g[band + "_obs_time"].to_numpy(float)
    ok = np.isfinite(f) & (f > 0) & np.isfinite(t); m = -2.5 * np.log10(f[ok]) + zp
    base = np.percentile(m, 35)
    a.plot(t[ok] + 2455197.5 - 2400000.5, m - base, mk, color=col, ms=2.8, mew=0, label=lab, alpha=0.9)
a.invert_yaxis(); a.set_xlabel("MJD"); a.set_ylabel(r"$\Delta$mag (relative to baseline)")
a.set_title(f"(a) Gaia DR4 {SID}", loc="left", fontsize=8, color=INK)
a.legend(frameon=False, ncol=3, loc="lower left", markerscale=1.6, fontsize=7)
a.grid(axis="y", color=GRID, lw=0.6); a.set_axisbelow(True)

e = pd.read_csv("catalog/extinction_law.csv"); r = e.A_BP_over_A_RP.to_numpy()
bins = np.arange(0.6, 2.21, 0.1)
b.hist(r, bins=bins, color=BLUE, edgecolor="#fcfcfb", linewidth=1.2)
med = np.median(r)
b.axvline(1.66, color=INK2, ls="--", lw=1); b.axvline(med, color=INK, lw=1)
top = b.get_ylim()[1]
b.text(1.68, top * 0.93, "diffuse ISM\n≈1.66", fontsize=7, color=INK2, va="top")
b.text(med - 0.03, top * 0.93, f"median\n{med:.2f}", fontsize=7, color=INK, va="top", ha="right")
b.set_xlabel(r"$A_{BP}/A_{RP}$ during event"); b.set_ylabel("stars")
b.set_title(f"(b) colour of the dimming, N = {len(r)}", loc="left", fontsize=8, color=INK)
fig.tight_layout(); fig.savefig("rnaas/fig1.pdf"); fig.savefig("rnaas/fig1.png", dpi=200)
print("median", med, "n", len(r), "grey<1.3", int((r < 1.3).sum()))

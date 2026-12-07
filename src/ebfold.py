import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = pd.read_csv("data/ebx/eb_results.csv"); ids = [int(x) for x in sys.argv[1].split(",")]
fig, axs = plt.subplots(len(ids), 2, figsize=(12, 2.6 * len(ids)), facecolor="#fcfcfb")
for k, sid in enumerate(ids):
    r = R[R.source_id == sid].iloc[0]; z = pd.read_csv(f"data/ebx/ztf/{sid}.csv"); z = z[(z.catflags == 0) & (z.magerr < 0.2)]
    mg = r.phot_g_mean_mag + 5 * np.log10(max(r.parallax, 1e-3) / 100) if r.parallax / r.parallax_error > 5 else np.nan
    for fid, c in (("zg", "#1baf7a"), ("zr", "#eb6834")):
        s = z[z.filtercode == fid]
        ph = (((s.mjd - 55197 - r.reference_time) * r.frequency - r.derived_primary_ecl_phase + 0.5) % 1) - 0.5
        axs[k, 0].plot(s.mjd, s.mag, ".", ms=2, color=c); axs[k, 1].plot(ph, s.mag, ".", ms=2, color=c)
    w = 0.5 * r.derived_primary_ecl_duration; axs[k, 1].axvspan(-w, w, color="#ebeae6")
    for a in axs[k]: a.invert_yaxis()
    axs[k, 0].set_title(f"{sid}  P={1/r.frequency:.1f} d  G={r.phot_g_mean_mag:.1f} BP-RP={r.bp_rp:.2f} M_G={mg:.1f}  VSX:{r.vsx_type} {r.vsx_period}", fontsize=8)
    axs[k, 1].set_title(f"ZTF folded on Gaia DR4 ephemeris (grey = predicted eclipse)  in-out={r.in_minus_out:.2f} mag, {r.sig:.0f}σ", fontsize=8)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=80)

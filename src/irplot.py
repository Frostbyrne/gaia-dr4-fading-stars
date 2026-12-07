import sys, numpy as np, pandas as pd, glob, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sid = int(sys.argv[1]); out = sys.argv[2]
lc = pd.concat([pd.read_parquet(f, filters=[("source_id", "=", sid)]) for f in glob.glob("data/*/*lc_*.parquet")])
z = pd.read_csv(f"data/xc/ztf/{sid}.csv"); n = pd.read_csv(f"data/neowise/{sid}.csv")
n = n[(n.qual_frame > 0) & (n.cc_flags.astype(str).str.zfill(4).str[:2] == "00") & n.w1mpro.notna()]
n["visit"] = np.round(n.mjd / 182.6).astype(int)
v = n.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median"),
                           e1=("w1mpro", lambda x: 1.25 * x.std() / np.sqrt(len(x))), e2=("w2mpro", lambda x: 1.25 * x.std() / np.sqrt(len(x))))
fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True, facecolor="#fcfcfb")
f = lc.g_flux.values; t = lc.g_obs_time.values + 55197; ok = f > 0
ax[0].plot(t[ok], 25.69 - 2.5 * np.log10(f[ok]), "o", ms=3, color="#52514e", label="Gaia G")
if "filtercode" in z:
    for fid, c in (("zg", "#1baf7a"), ("zr", "#eb6834")):
        s = z[(z.filtercode == fid) & (z.catflags == 0)]; ax[0].plot(s.mjd, s.mag, ".", ms=2, color=c, label=f"ZTF {fid[1]}")
ax[0].invert_yaxis(); ax[0].set_ylabel("optical mag"); ax[0].legend(fontsize=7, frameon=False)
ax[1].errorbar(v.mjd, v.w1, v.e1, fmt="o", color="#2a78d6", label="NEOWISE W1 (3.4 µm)")
ax[1].errorbar(v.mjd, v.w2, v.e2, fmt="^", color="#6250d6", label="NEOWISE W2 (4.6 µm)")
ax[1].invert_yaxis(); ax[1].set_ylabel("IR mag"); ax[1].set_xlabel("MJD"); ax[1].legend(fontsize=7, frameon=False)
ax[0].set_title(f"Gaia DR4 {sid}: optical vs mid-infrared", fontsize=10)
for a in ax:
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig(out, dpi=90)
print(v.to_string())

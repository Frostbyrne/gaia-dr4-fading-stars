"""Batch optical-to-mid-IR extinction ratios for gold dimming stars.

For each star, every NEOWISE visit (6-month cadence, ~1-day blocks) is paired with contemporaneous optical photometry:
ZTF r median within +-15 d if available, else Gaia G median within +-15 d. Then dW1 and dW2 are regressed against the
optical magnitude (slope = A_W/A_opt). Only stars whose paired optical magnitudes span >= 0.3 mag are fitted, so that a
dimming episode is actually sampled. ISM reference: A_W1/A_r ~ 0.07, A_W2/A_r ~ 0.05 (Wang & Chen 2019);
A_W1/A_G ~ 0.08.
Usage: python irbatch.py gold.csv OUT.csv
"""
import sys, glob, os, numpy as np, pandas as pd

G = pd.read_csv(sys.argv[1])
lc = pd.concat([pd.read_parquet(f) for f in glob.glob("data/*/*lc_*.parquet")])
lc = lc[lc.source_id.isin(G.source_id) & (lc.g_flux > 0)]
lc["mjd"] = lc.g_obs_time + 55197.0
lc["G"] = 25.69 - 2.5 * np.log10(lc.g_flux)
rng = np.random.default_rng(0)
rows = []
for sid in G.source_id:
    nf = f"data/neowise/{sid}.csv"
    if not os.path.exists(nf):
        continue
    n = pd.read_csv(nf)
    n = n[(n.qual_frame > 0) & (n.cc_flags.astype(str).str.zfill(4).str[:2] == "00") & n.w1mpro.notna()]
    if len(n) < 10:
        continue
    n["visit"] = np.round(n.mjd / 182.6).astype(int)
    v = n.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median")).reset_index()
    zf = f"data/xc/ztf/{sid}.csv"
    z = pd.read_csv(zf) if os.path.exists(zf) and os.path.getsize(zf) > 10 else pd.DataFrame()
    zr = z[(z.filtercode == "zr") & (z.catflags == 0)] if "filtercode" in z else pd.DataFrame(columns=["mjd", "mag"])
    g = lc[lc.source_id == sid]
    opt, band = [], []
    for t in v.mjd:
        s = zr[abs(zr.mjd - t) < 15]
        if len(s) >= 2:
            opt.append(s.mag.median()); band.append("r"); continue
        s = g[abs(g.mjd - t) < 15]
        if len(s) >= 1:
            opt.append(s.G.median()); band.append("G"); continue
        opt.append(np.nan); band.append("")
    v["opt"] = opt; v["band"] = band
    for b in ("r", "G"):
        u = v[(v.band == b)].dropna(subset=["opt", "w1", "w2"])
        if len(u) < 4 or u.opt.max() - u.opt.min() < 0.3:
            continue
        A = np.vstack([u.opt, np.ones(len(u))]).T
        res = {}
        for w in ("w1", "w2"):
            k = np.linalg.lstsq(A, u[w], rcond=None)[0][0]
            bs = [np.linalg.lstsq(A[i], u[w].values[i], rcond=None)[0][0] for i in (rng.choice(len(u), len(u)) for _ in range(500))]
            res[w] = (k, np.std(bs))
        rows.append(dict(source_id=sid, optical_band=b, n_pairs=len(u), opt_range=float(u.opt.max() - u.opt.min()),
                         A_W1_over_A_opt=res["w1"][0], err_W1=res["w1"][1], A_W2_over_A_opt=res["w2"][0], err_W2=res["w2"][1]))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], index=False)
print(R.round(3).to_string())

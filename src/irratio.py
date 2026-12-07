"""Optical-to-mid-IR extinction ratio during dimming: pair each NEOWISE visit with contemporaneous ZTF r (+-15 d median)
and regress dW vs dr (slope = A_W/A_r). ISM reference (Wang & Chen 2019, R_V=3.1): A_W1/A_r ~ 0.07, A_W2/A_r ~ 0.05."""
import sys, numpy as np, pandas as pd
sid = int(sys.argv[1])
z = pd.read_csv(f"data/xc/ztf/{sid}.csv"); z = z[(z.filtercode == "zr") & (z.catflags == 0)]
n = pd.read_csv(f"data/neowise/{sid}.csv"); n = n[(n.qual_frame > 0) & (n.cc_flags.astype(str).str.zfill(4).str[:2] == "00")]
n["visit"] = np.round(n.mjd / 182.6).astype(int)
v = n.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median")).reset_index()
v["r"] = [z[(abs(z.mjd - t) < 15)].mag.median() for t in v.mjd]
v = v.dropna()
for b in ("w1", "w2"):
    A = np.vstack([v.r, np.ones(len(v))]).T; (k, c), res, *_ = np.linalg.lstsq(A, v[b], rcond=None)
    bs = []
    rng = np.random.default_rng(0)
    for _ in range(1000):
        i = rng.choice(len(v), len(v)); bs.append(np.linalg.lstsq(A[i], v[b].values[i], rcond=None)[0][0])
    print(f"{sid} A_{b.upper()}/A_r = {k:.3f} +- {np.std(bs):.3f}  (n={len(v)} paired visits, r range {v.r.max()-v.r.min():.2f} mag)")

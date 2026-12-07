import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, glob
lc = pd.concat([pd.read_parquet(f) for f in glob.glob(sys.argv[1])]); ids = [int(x) for x in sys.argv[3].split(",")]
fig, axs = plt.subplots(len(ids), 1, figsize=(10, 2.2 * len(ids)))
for ax, sid in zip(np.atleast_1d(axs), ids):
    g = lc[lc.source_id == sid]
    for b, c, zp in (("g", "k", 25.69), ("bp", "b", 25.34), ("rp", "r", 24.76)):
        f = g[b + "_flux"].to_numpy(float); t = g[b + "_obs_time"].to_numpy(float); ok = f > 0
        m = -2.5 * np.log10(f[ok]) + zp; ax.plot(t[ok], m - np.median(m), ".", color=c, ms=3)
    ax.invert_yaxis(); ax.set_title(str(sid), fontsize=8, pad=2)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=70)

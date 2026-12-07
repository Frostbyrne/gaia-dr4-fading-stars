"""Stage 1b: medium cuts on stage-1 candidates -> candidate list for light-curve extraction.
Usage: python refine.py OUT_PREFIX cand_*.parquet"""
import sys, pandas as pd
EXCL = ['in_vari_yso','in_vari_agn','in_vari_long_period_variable','in_vari_cepheid','in_vari_rrlyrae',
        'in_vari_microlensing','in_vari_eclipsing_binary']
out, files = sys.argv[1], sys.argv[2:]
keep = []
for f in files:
    d = pd.read_parquet(f)
    m = ((d.num_selected_g_fov >= 30) & (d.num_selected_bp >= 15) & (d.num_selected_rp >= 15)
         & (d.skewness_mag_g_fov > 1.5) & (d.range_mag_g_fov > 0.3) & (d.abbe_mag_g_fov < 0.6)
         & (d.pearson_mag_g_bp > 0.5) & (d.pearson_mag_g_rp > 0.5) & ~d[EXCL].any(axis=1)).fillna(False)
    keep.append(d[m]); print(f, len(d), int(m.sum()), flush=True)
k = pd.concat(keep)
k.to_parquet(out + ".parquet")
open(out + ".txt", "w").write("\n".join(map(str, k.source_id)) + "\n")
print("TOTAL", len(k))

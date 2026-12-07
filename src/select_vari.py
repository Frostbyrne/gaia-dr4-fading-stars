"""Stage 1: stream Gaia DR4 vari_summary bulk files and keep loose 'dimmer' candidates.
Usage: python select_vari.py SIZES_FILE SHARD NSHARDS OUT.parquet
Loose cuts (refined later offline): >=20 G FoV epochs, G range > 0.25 mag, G-mag skewness > 0.8
(positive magnitude skew = excursions toward faint = dimming episodes)."""
import sys, os, io, time, urllib.request
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/"
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
MODE = sys.argv[5] if len(sys.argv) > 5 else "A"
files = [l.split()[0][2:] for l in open(sizes) if l.strip()]
mine = files[shard::nsh]
tabs, nin = [], 0
def get(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url, timeout=300) as r: return r.read()
        except Exception as e:
            print("retry", url, e, flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError(url)
for i, f in enumerate(mine):
    t = pq.read_table(io.BytesIO(get(BASE + f)))
    nin += t.num_rows
    if MODE == "A":
        m = pc.and_(pc.and_(pc.greater_equal(t["num_selected_g_fov"], 20), pc.greater(t["range_mag_g_fov"], 0.25)),
                    pc.greater(t["skewness_mag_g_fov"], 0.8))
    else:  # pathway B: long, smooth, deep variations (any skew > -0.5), incl. Gaia LPV class
        m = pc.greater_equal(t["num_selected_g_fov"], 30)
        for c, op, v in (("range_mag_g_fov", pc.greater, 0.8), ("abbe_mag_g_fov", pc.less, 0.2),
                         ("pearson_mag_g_bp", pc.greater, 0.5), ("pearson_mag_g_rp", pc.greater, 0.5),
                         ("skewness_mag_g_fov", pc.greater, -0.5)):
            m = pc.and_(m, op(t[c], v))
    m = pc.fill_null(m, False)
    s = t.filter(m)
    tabs.append(s)
    print(i, len(mine), f, t.num_rows, s.num_rows, flush=True)
res = pa.concat_tables(tabs) if tabs else None
pq.write_table(res, out)
print("TOTAL in", nin, "kept", res.num_rows)
open(out + ".count", "w").write(f"{nin} {res.num_rows}\n")

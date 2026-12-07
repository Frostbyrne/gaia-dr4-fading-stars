"""Stage 1 (halo wide binaries): column-projected HTTP reads of Gaia DR4 gaia_source; keep stars with
parallax_over_error > 5 (after tentative_parallax_bias) and tangential velocity v_t = 4.74 mu / plx > 180 km/s.
Usage: python select_halo.py SIZES SHARD NSHARDS OUT.parquet"""
import sys, time, numpy as np, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, fsspec, concurrent.futures as cf
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"
COLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "tentative_parallax_bias", "pmra", "pmra_error", "pmdec",
        "pmdec_error", "pmra_pmdec_corr", "ruwe", "phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error",
        "ipd_frac_multi_peak"]
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
files = [l.split()[0][2:] for l in open(sizes) if l.strip()][shard::nsh]
def work(f):
    fs = fsspec.filesystem("https", block_size=16 << 20)
    for k in range(6):
        try:
            with fs.open(BASE + f, "rb") as fh:
                pf = pq.ParquetFile(fh); cols = [c for c in COLS if c in pf.schema_arrow.names]
                t = pf.read(columns=cols)
            break
        except Exception as e:
            print("retry", f, e, flush=True); time.sleep(10 * (k + 1))
    else:
        print("FAILED", f, flush=True); return None
    bias = pc.fill_null(t["tentative_parallax_bias"], 0.0) if "tentative_parallax_bias" in t.column_names else 0.0
    plx = pc.subtract(t["parallax"], bias)
    poe = pc.divide(plx, t["parallax_error"])
    pm = pc.sqrt(pc.add(pc.multiply(t["pmra"], t["pmra"]), pc.multiply(t["pmdec"], t["pmdec"])))
    vt = pc.divide(pc.multiply(pm, 4.74047), plx)
    m = pc.fill_null(pc.and_(pc.greater(poe, 5.0), pc.greater(vt, 180.0)), False)
    s = t.filter(m)
    print(f, t.num_rows, s.num_rows, flush=True)
    return s
tabs = []
with cf.ThreadPoolExecutor(6) as ex:
    for s in ex.map(work, files):
        if s is not None and s.num_rows: tabs.append(s)
pq.write_table(pa.concat_tables(tabs, promote_options="default"), out)
print("kept", sum(x.num_rows for x in tabs))

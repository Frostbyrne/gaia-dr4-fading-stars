"""Column-projected, filtered reads of Euclid DR1 HATS catalogues on IRSA's anonymous S3, sharded across jobs.
Usage: python hats_select.py TABLE SHARD NSHARDS OUT.parquet MODE [IDFILE]
MODE fg : phz_physical_parameters_wide -> red, massive foreground galaxies (0.2<z_phot<0.9, logM*>10.8, log sSFR<-10.5)
MODE spe: spectro_z_spe_galaxy_candidates_wide restricted to object_ids in IDFILE (all ranks)
MODE lin: spectro_line_features_spe_line_features_wide restricted to object_ids in IDFILE"""
import sys, time, numpy as np, pyarrow as pa, pyarrow.fs as pafs, pyarrow.parquet as pq, pyarrow.compute as pc, concurrent.futures as cf
table, shard, nsh, out, mode = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
s3 = pafs.S3FileSystem(anonymous=True, region="us-east-1")
B = "nasa-irsa-euclid-dr1/contributed/dr1/hats/reformatted_catalogs/" + table + "/"
sub = [i.path for i in s3.get_file_info(pafs.FileSelector(B)) if i.type == 3 and "index" not in i.path and "margin" not in i.path][0]
files = sorted(i.path for i in s3.get_file_info(pafs.FileSelector(sub + "/dataset", recursive=True)) if i.path.endswith(".parquet"))[shard::nsh]
ids = None
if len(sys.argv) > 6:
    ids = pa.array(np.unique(pq.read_table(sys.argv[6], columns=["object_id"]).column(0).to_numpy()))
COLS = {"fg": ["object_id", "ra_from_object_id", "dec_from_object_id", "phz_pp_median_redshift", "phz_pp_68_redshift",
               "phz_pp_median_stellarmass", "phz_pp_median_sfr", "phz_pp_median_sfhage"],
        "spe": ["object_id", "spe_rank", "spe_z", "spe_z_err", "spe_z_prob", "spe_z_rel", "spe_z_reduced_chi2",
                "spe_z_cont_reduced_chi2", "spe_subclass", "spe_cont_snr"],
        "lin": ["object_id", "spe_rank", "spe_line_name", "spe_line_n_dith", "spe_line_central_wl_gf", "spe_line_flux_gf",
                "spe_line_flux_err_gf", "spe_line_snr_gf", "spe_line_ew_gf", "spe_line_fwhm_gf", "spe_line_qual_gf", "spe_line_flag"]}[mode]
def work(f):
    for k in range(6):
        try:
            t = pq.read_table(f, filesystem=s3, columns=COLS); break
        except Exception as e:
            print("retry", f, e, flush=True); time.sleep(10 * (k + 1))
    else:
        print("FAILED", f, flush=True); return None
    if mode == "fg":
        z, m, sfr = t["phz_pp_median_redshift"], t["phz_pp_median_stellarmass"], t["phz_pp_median_sfr"]
        keep = pc.and_(pc.and_(pc.greater(z, 0.2), pc.less(z, 0.9)),
                       pc.and_(pc.greater(m, 10.8), pc.less(pc.subtract(sfr, m), -10.5)))
    else:
        keep = pc.is_in(t["object_id"], value_set=ids)
    return t.filter(pc.fill_null(keep, False))
tabs = []
with cf.ThreadPoolExecutor(6) as ex:
    for i, s in enumerate(ex.map(work, files)):
        if s is not None and s.num_rows: tabs.append(s)
        if i % 10 == 0: print(i, len(files), flush=True)
pq.write_table(pa.concat_tables(tabs) if tabs else pa.table({c: [] for c in COLS}), out)
print("kept", sum(x.num_rows for x in tabs))

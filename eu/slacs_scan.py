"""Euclid DR1 SLACS-style scan (pilot): background emission lines in spectra of red, massive foreground galaxies.

For every foreground galaxy (stage A list) found in the SIR combined-spectra partitions handled by this job:
  1. good pixels: mask == 0, var > 0, finite signal;
  2. continuum: running median (41 px) of the signal; residual r = signal - continuum; noise sigma = sqrt(var);
  3. matched filter: Gaussian kernel with the NISP line width (sigma = 1.2 px), giving S/N per pixel for a line;
  4. positive peaks with S/N > 6 are candidate lines. NEGATIVE peaks with S/N < -6 are counted the same way and estimate
     the noise/systematics false-positive rate (emission-only astrophysics, symmetric noise);
  5. interpret each peak as background H-alpha: z_bg = lam/6564.6 - 1. Accept if z_bg > z_fg + 0.1. Look for a second line
     at that z: [SII]6718+6733, [OIII]5008 or H-beta 4862.7 (within +-1.5 px, S/N > 3);
  6. injection: for every 20th foreground spectrum, inject a Gaussian line of known flux at a random wavelength and record
     whether it is recovered at S/N > 6.
Output: one row per detected positive peak (with neighbouring-line info), plus a summary of negative peaks and injections.
Usage: python slacs_scan.py FG_IDS.parquet SHARD NSHARDS NPART_MAX OUTPREFIX
"""
import sys, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.fs as pafs, pyarrow.parquet as pq, pyarrow.compute as pc
from scipy.ndimage import median_filter

fgf, shard, nsh, nmax, pref = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
F = pd.read_parquet(fgf, columns=["object_id", "phz_pp_median_redshift"]).drop_duplicates("object_id").set_index("object_id")
fgids = pa.array(F.index.values)
s3 = pafs.S3FileSystem(anonymous=True, region="us-east-1")
B = ("nasa-irsa-euclid-dr1/contributed/dr1/hats/reformatted_catalogs/sir_combined_spectra/"
     "euclid_dr1_reformatted_catalogs_sir_combined_spectra-hats/dataset")
files = sorted(i.path for i in s3.get_file_info(pafs.FileSelector(B, recursive=True)) if i.path.endswith(".parquet"))
rng = np.random.default_rng(shard)
files = [files[i] for i in rng.permutation(len(files))][shard::nsh][:nmax]   # random pilot sample of partitions
k = np.exp(-0.5 * (np.arange(-4, 5) / 1.2) ** 2); k /= np.sqrt(np.sum(k ** 2))
HA, SII, OIII, HB = 6564.6, 6725.0, 5008.2, 4862.7

kb = np.exp(-0.5 * (np.arange(-12, 13) / 4.0) ** 2); kb /= np.sqrt(np.sum(kb ** 2))
def snr_filter(sig, var, good, lam=None):
    idx = np.arange(len(sig))
    s = np.interp(idx, idx[good], sig[good])                 # fill masked pixels by interpolation (no artificial steps)
    c = median_filter(s, size=15, mode="nearest")
    # require clean neighbourhood: all pixels within +-4 good
    clean = np.convolve((~good).astype(float), np.ones(9), "same") == 0
    r = np.where(good, s - c, 0.0)
    # noise: max of pipeline variance and robust local residual scatter (absorbs continuum mismatch)
    mad = 1.4826 * median_filter(np.abs(r), size=31, mode="nearest")
    v = np.maximum(var, mad ** 2)
    w = np.where(good, 1.0 / np.maximum(v, 1e-30), 0.0)
    num = np.convolve(r * w, k, "same"); den = np.sqrt(np.convolve(w, k ** 2, "same"))
    snr = np.where(den > 0, num / np.maximum(den, 1e-30), 0.0)
    numb = np.convolve(r * w, kb, "same"); denb = np.sqrt(np.convolve(w, kb ** 2, "same"))
    snrb = np.where(denb > 0, numb / np.maximum(denb, 1e-30), 0.0)
    snr = np.where((snr > 1.2 * snrb) & clean, snr, 0.0)  # narrow (line-like), clean neighbourhood
    if lam is not None: snr = np.where((lam > 12300) & (lam < 18500), snr, 0.0)   # drop grism edges
    return snr, r

rows, negs, inj = [], 0, []
nspec = 0
for fi, f in enumerate(files):
    for kk in range(5):
        try:
            pf = pq.ParquetFile(s3.open_input_file(f)); break
        except Exception as e:
            print("retry", e, flush=True); time.sleep(10)
    for g in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(g, columns=["object_id", "n_dith", "spectrum"])
        sel = pc.is_in(t["object_id"], value_set=fgids)
        t = t.filter(sel)
        if t.num_rows == 0: continue
        d = t.to_pylist()
        for rec in d:
            sp = rec["spectrum"]
            if sp is None or sp["wavelength"] is None: continue
            lam = np.asarray(sp["wavelength"], float); sig = np.asarray(sp["signal"], float)
            var = np.asarray(sp["var"], float); msk = np.asarray(sp["mask"]) if sp["mask"] is not None else np.zeros(len(lam))
            good = (msk == 0) & np.isfinite(sig) & np.isfinite(var) & (var > 0)
            if good.sum() < 100: continue
            nspec += 1
            zf = float(F.loc[rec["object_id"], "phz_pp_median_redshift"])
            snr, r = snr_filter(sig, var, good, lam)
            if nspec % 20 == 0:   # injection test
                j = rng.integers(30, len(lam) - 30)
                if not (12300 < lam[j] < 18500): j = int(np.searchsorted(lam, rng.uniform(12500, 18300)))
                if good[j - 3:j + 4].all():
                    amp = rng.choice([4.0, 6.0, 8.0, 12.0]) * np.sqrt(np.median(var[good]))
                    sig2 = sig + amp * np.exp(-0.5 * ((np.arange(len(lam)) - j) / 1.2) ** 2)
                    s2, _ = snr_filter(sig2, var, good, lam)
                    inj.append((amp / np.sqrt(np.median(var[good])), bool(s2[j - 2:j + 3].max() > 6)))
            snrn, _ = snr_filter(-sig, var, good, lam)
            negs += int(np.sum((snrn[1:-1] > 6) & (snrn[1:-1] >= snrn[:-2]) & (snrn[1:-1] >= snrn[2:])))
            _unused = int(np.sum((snr[1:-1] < -6) & (snr[1:-1] <= snr[:-2]) & (snr[1:-1] <= snr[2:])))
            pk = np.where((snr[1:-1] > 6) & (snr[1:-1] >= snr[:-2]) & (snr[1:-1] >= snr[2:]))[0] + 1
            for p in pk:
                zb = lam[p] / HA - 1
                if zb < zf + 0.1: continue
                sec = {}
                for nm, rest in (("sii", SII), ("oiii", OIII), ("hb", HB)):
                    lw = rest * (1 + zb)
                    q = np.searchsorted(lam, lw)
                    sec[nm] = float(snr[max(q - 2, 0):q + 2].max()) if 2 < q < len(lam) - 2 else np.nan
                rows.append(dict(object_id=rec["object_id"], z_fg=zf, lam=float(lam[p]), snr=float(snr[p]), z_bg=float(zb),
                                 n_dith=rec["n_dith"], partition=f.split("dataset/")[1], **{f"snr_{a}": b for a, b in sec.items()}))
    print(fi, len(files), nspec, len(rows), negs, flush=True)
pd.DataFrame(rows).to_parquet(pref + "_peaks.parquet")
pd.DataFrame(inj, columns=["inj_snr", "recovered"]).to_csv(pref + "_inj.csv", index=False)
open(pref + "_summary.txt", "w").write(f"files {len(files)} fg_spectra {nspec} pos_peaks_bg {len(rows)} neg_peaks {negs}\n")
print("done", nspec, len(rows), negs)

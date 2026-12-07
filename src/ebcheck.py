"""Long-period (P>200 d) Gaia DR4 eclipsing-binary candidates with long primary eclipses (epsilon-Aur-like search):
independent ephemeris test with ZTF + known-object cross-match.

For each candidate the Gaia DR4 eclipse model (vari_eclipsing_binary: frequency, reference_time,
derived_primary_ecl_phase, derived_primary_ecl_duration, derived_primary_ecl_depth) predicts when eclipses occur.
ZTF (2018-2025) largely post-dates the Gaia DR4 window (2014.6-2020.0), so folding ZTF on the Gaia ephemeris is an
out-of-sample prediction test: a correct period/phase puts ZTF points inside the predicted eclipse window fainter
than those outside. We report the in-minus-out median depth, its bootstrap significance, and the number of distinct
predicted eclipses that ZTF actually sampled.
Usage: python ebcheck.py eb_long.csv eb_long_attrs.csv OUTDIR
"""
import sys, os, io, json, time, requests, numpy as np, pandas as pd, concurrent.futures as cf

C = pd.read_csv(sys.argv[1]).merge(pd.read_csv(sys.argv[2])[["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error",
                                                               "bp_rp", "phot_g_mean_mag", "ruwe"]], on="source_id")
od = sys.argv[3]; os.makedirs(od + "/ztf", exist_ok=True); os.makedirs(od + "/meta", exist_ok=True)

def get(url, data=None):
    for k in range(5):
        try:
            r = requests.post(url, data=data, timeout=150) if data else requests.get(url, timeout=150)
            if r.ok and "Human Verification" not in r.text: return r.text
        except Exception: pass
        time.sleep(5 * (k + 1))
    return ""

def viz(src, ra, dec, cols):
    t = get(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={src}&-c={ra}%20{dec:+}&-c.rs=3&-out={cols}&-sort=_r")
    L = [l for l in t.splitlines() if l and not l.startswith("#")]
    return [x.strip() for x in L[3].split("\t")] if len(L) > 3 else None

def simbad(ra, dec):
    q = (f"SELECT main_id, otype FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{3/3600}))=1")
    t = get("https://simbad.harvard.edu/simbad/sim-tap/sync", dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    d = pd.read_csv(io.StringIO(t)) if t.strip() else pd.DataFrame()
    return (d.main_id.iloc[0], d.otype.iloc[0]) if len(d) else ("", "")

def fetch(r):
    sid = int(r.source_id); zf = f"{od}/ztf/{sid}.csv"; mf = f"{od}/meta/{sid}.json"
    if not os.path.exists(zf):
        t = get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{:.6f}%20{:.6f}%200.000417"
                "&BANDNAME=g,r&FORMAT=csv&BAD_CATFLAGS_MASK=32768".format(r.ra, r.dec))
        open(zf, "w").write(t)
    if not os.path.exists(mf):
        v = viz("B/vsx/vsx", r.ra, r.dec, "Name,Type,Period"); a = viz("II/366/catalog", r.ra, r.dec, "ID,Type,Per")
        s = simbad(r.ra, r.dec)
        json.dump(dict(vsx_name=(v or [""])[0], vsx_type=(v or ["", ""])[1] if v else "", vsx_period=(v or ["", "", ""])[2] if v else "",
                       asassn_type=(a or ["", ""])[1] if a else "", asassn_period=(a or ["", "", ""])[2] if a else "",
                       simbad_id=s[0], simbad_otype=s[1]), open(mf, "w"))
    return sid

with cf.ThreadPoolExecutor(4) as ex:
    list(ex.map(fetch, [r for r in C.itertuples()]))

rng = np.random.default_rng(0); rows = []
for r in C.itertuples():
    sid = int(r.source_id); meta = json.load(open(f"{od}/meta/{sid}.json"))
    res = dict(source_id=sid, **meta, ztf_n=0, n_ecl_sampled=0, in_minus_out=np.nan, sig=np.nan, ztf_band="")
    try:
        z = pd.read_csv(f"{od}/ztf/{sid}.csv")
    except Exception:
        z = pd.DataFrame()
    if "filtercode" in z:
        z = z[(z.catflags == 0) & (z.magerr < 0.2)]
        best = None
        for fid in ("zr", "zg"):
            s = z[z.filtercode == fid]
            if len(s) < 40: continue
            ph = (((s.mjd.values - 55197.0 - r.reference_time) * r.frequency) % 1.0)
            dph = np.abs(((ph - r.derived_primary_ecl_phase + 0.5) % 1.0) - 0.5)
            inn = dph < 0.5 * r.derived_primary_ecl_duration * 0.8   # central 80% of the predicted eclipse
            out = dph > 0.5 * r.derived_primary_ecl_duration * 1.5
            if inn.sum() < 5 or out.sum() < 20:
                if best is None: best = (fid, len(s), 0, np.nan, np.nan)
                continue
            m = s.mag.values; d = np.median(m[inn]) - np.median(m[out])
            bs = [np.median(rng.choice(m[inn], inn.sum())) - np.median(rng.choice(m[out], out.sum())) for _ in range(300)]
            cyc = np.floor((s.mjd.values[inn] - 55197.0 - r.reference_time) * r.frequency)
            cand = (fid, len(s), len(np.unique(cyc)), d, d / (np.std(bs) + 1e-3))
            if best is None or np.nan_to_num(cand[4]) > np.nan_to_num(best[4]): best = cand
        if best:
            res.update(ztf_band=best[0], ztf_n=best[1], n_ecl_sampled=best[2], in_minus_out=best[3], sig=best[4])
    rows.append(res)
R = C.merge(pd.DataFrame(rows), on="source_id")
R["known"] = (R.vsx_name.fillna("") != "") | R.simbad_otype.fillna("").isin(["EB*", "Al*", "bL*", "WU*", "El*", "SB*", "LP*", "Mi*", "Y*O", "Or*", "TT*", "Ae*", "RC*", "C*"]) | (R.asassn_type.fillna("") != "")
R["ephem_confirmed"] = (R.in_minus_out > np.maximum(0.1, 0.4 * R.derived_primary_ecl_depth)) & (R.sig > 5) & (R.n_ecl_sampled >= 1)
R.to_csv(od + "/eb_results.csv", index=False)
print(len(R), "candidates;", int(R.known.sum()), "known;", int((R.ztf_n > 0).sum()), "with ZTF;",
      int(R.ephem_confirmed.sum()), "ephemeris confirmed by ZTF;", int((R.ephem_confirmed & ~R.known).sum()), "confirmed and new")

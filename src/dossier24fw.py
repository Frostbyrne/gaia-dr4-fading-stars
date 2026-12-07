"""Per-object follow-up dossiers for ASASSN-24fw-like candidates.
Usage: dossier24fw.py <source_id> [...]   (writes followup/<sid>/)"""
import sys, os, io, json, time, warnings, glob
import numpy as np, pandas as pd, requests, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
from astroquery.gaia import Gaia
import astropy.units as u
from astropy.coordinates import SkyCoord
import pyarrow.parquet as pq

R = pd.read_csv("followup/ranking_24fw.csv").set_index("source_id")
ZP = dict(g=25.6874, bp=25.3385, rp=24.7479)
LCF = glob.glob("data/all/*.parquet") + glob.glob("data/lcB/*.parquet")
UA = {"User-Agent": "gaia-dr4-fading-stars/1.0 (+https://github.com/Frostbyrne/gaia-dr4-fading-stars)"}

def gaia_lc(sid):
    for f in LCF:
        t = pq.read_table(f, filters=[("source_id", "=", sid)]).to_pandas()
        if len(t): break
    rows = []
    for b in ("g", "bp", "rp"):
        tt = np.concatenate(t[b + "_obs_time"].to_numpy()) if t[b + "_obs_time"].dtype == object else t[b + "_obs_time"].to_numpy(float)
        ff = np.concatenate(t[b + "_flux"].to_numpy()) if t[b + "_flux"].dtype == object else t[b + "_flux"].to_numpy(float)
        ee = np.concatenate(t[b + "_flux_error"].to_numpy()) if t[b + "_flux_error"].dtype == object else t[b + "_flux_error"].to_numpy(float)
        ok = np.isfinite(tt) & (ff > 0)
        m = -2.5 * np.log10(ff[ok]) + ZP[b]; me = 1.0857 * ee[ok] / ff[ok]
        rows.append(pd.DataFrame(dict(survey="Gaia", band=b.upper() if b != "g" else "G", mjd=tt[ok] + 55197.5, mag=m, err=me)))
    return pd.concat(rows)

def ztf_lc(ra, dec):
    url = ("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{:.6f}%20{:.6f}%200.000417"
           "&BAD_CATFLAGS_MASK=32768&FORMAT=CSV").format(ra, dec)
    for k in range(4):
        try:
            r = requests.get(url, timeout=180, headers=UA)
            if r.ok:
                z = pd.read_csv(io.StringIO(r.text))
                if len(z) == 0: return pd.DataFrame(columns=["survey", "band", "mjd", "mag", "err"])
                z = z[z.catflags == 0]
                return pd.DataFrame(dict(survey="ZTF", band=z.filtercode.str[1:], mjd=z.mjd, mag=z.mag, err=z.magerr))
        except Exception as e: print("ztf retry", e)
        time.sleep(10)
    return pd.DataFrame(columns=["survey", "band", "mjd", "mag", "err"])

def neowise_lc(sid, ra, dec):
    f = f"data/neowise/{sid}.csv"
    if not os.path.exists(f) or sum(1 for _ in open(f)) < 3:
        adql = (f"SELECT mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags FROM neowiser_p1bs_psd "
                f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{2.5/3600}))=1")
        r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql), timeout=300, headers=UA)
        open(f, "w").write(r.text)
    d = pd.read_csv(f)
    if len(d) == 0: return pd.DataFrame(columns=["survey", "band", "mjd", "mag", "err"])
    d = d[(d.qual_frame > 0) & (d.cc_flags.astype(str).str.zfill(4).str[:2] == "00")]
    d["visit"] = np.round(d.mjd / 182.6).astype(int)
    out = []
    for b in ("w1", "w2"):
        v = d[d[b + "mpro"].notna()].groupby("visit").agg(mjd=("mjd", "median"), mag=(b + "mpro", "median"),
                                                        err=(b + "mpro", lambda x: 1.2533 * np.std(x) / np.sqrt(max(len(x), 1))), n=("mjd", "size"))
        v = v[v.n >= 3]
        out.append(pd.DataFrame(dict(survey="NEOWISE", band=b.upper(), mjd=v.mjd, mag=v.mag, err=v.err)))
    return pd.concat(out)

# --- SED ---
LAM = {"G": 0.6218, "BP": 0.5110, "RP": 0.7769, "g": 0.481, "r": 0.617, "i": 0.752, "z": 0.866, "y": 0.962,
       "J": 1.235, "H": 1.662, "Ks": 2.159, "W1": 3.353, "W2": 4.603, "W3": 11.56, "W4": 22.09}
F0 = {"G": 3228.75, "BP": 3552.01, "RP": 2554.95, "J": 1594, "H": 1024, "Ks": 666.7, "W1": 309.54, "W2": 171.79, "W3": 31.676, "W4": 8.363}
def _irsa(adql):
    r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql), timeout=180, headers=UA)
    return pd.read_csv(io.StringIO(r.text)) if r.ok else pd.DataFrame()
def sed(ra, dec, gmag, bp, rp):
    pts = [("G", gmag, 0.003), ("BP", bp, 0.005), ("RP", rp, 0.005)]
    cone = f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{2.5/3600}))=1"
    tm = _irsa(f"SELECT j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,ph_qual FROM fp_psc WHERE {cone}")
    if len(tm):
        t = tm.iloc[0]
        for b, k, i in (("J", "j", 0), ("H", "h", 1), ("Ks", "k", 2)):
            if pd.notna(t[k + "_m"]) and pd.notna(t[k + "_msigcom"]) and str(t.ph_qual).ljust(3)[i] in "ABC": pts.append((b, float(t[k + "_m"]), float(t[k + "_msigcom"])))
    aw = _irsa(f"SELECT w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro,ph_qual,cc_flags FROM allwise_p3as_psd WHERE {cone}")
    if len(aw):
        t = aw.iloc[0]
        for i, b in enumerate(("W1", "W2", "W3", "W4")):
            k = b.lower()
            if pd.notna(t[k + "sigmpro"]) and str(t.ph_qual).ljust(4)[i] in "AB" and str(t.cc_flags).zfill(4)[i] == "0": pts.append((b, float(t[k + "mpro"]), float(t[k + "sigmpro"])))
    if dec > -30:
        try:
            r = requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
                             params=dict(ra=ra, dec=dec, radius=1.5/3600, nDetections__gte=3, columns="[gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr,iMeanPSFMag,iMeanPSFMagErr,zMeanPSFMag,zMeanPSFMagErr,yMeanPSFMag,yMeanPSFMagErr,nDetections]"), timeout=120, headers=UA)
            p = pd.read_csv(io.StringIO(r.text)) if r.ok and r.text.strip() else pd.DataFrame()
            if len(p):
                t = p.sort_values("nDetections").iloc[-1]
                for b in "grizy":
                    m, e = t[b + "MeanPSFMag"], t[b + "MeanPSFMagErr"]
                    if pd.notna(m) and m > 12.5 and m > -900: pts.append((b, float(m), max(float(e), 0.02)))
        except Exception as e: print("ps1", e)
    else:
        try:
            r = requests.get("https://skymapper.anu.edu.au/sm-cone/public/query", params=dict(RA=ra, DEC=dec, SR=2/3600, RESPONSEFORMAT="CSV"), timeout=120, headers=UA)
            p = pd.read_csv(io.StringIO(r.text)) if r.ok and r.text.strip() else pd.DataFrame()
            if len(p):
                t = p.iloc[0]
                for b in "griz":
                    if b + "_psf" in p.columns and pd.notna(t[b + "_psf"]): pts.append((b, float(t[b + "_psf"]), max(float(t.get("e_" + b + "_psf", 0.03)), 0.02)))
        except Exception as e: print("skymapper", e)
    d = pd.DataFrame(pts, columns=["band", "mag", "err"]); d["lam_um"] = d.band.map(LAM)
    def fjy(r):
        if r.band in F0: return F0[r.band] * 10 ** (-0.4 * r.mag)
        return 3631 * 10 ** (-0.4 * r.mag)   # PS1/SkyMapper AB
    d["fnu_Jy"] = d.apply(fjy, axis=1); d["efnu_Jy"] = d.fnu_Jy * d.err.clip(lower=0.02) / 1.0857
    d["nuFnu"] = d.fnu_Jy * 1e-23 * 2.998e14 / d.lam_um    # erg/s/cm2
    return d

def bb_nuFnu(lam_um, T, s):
    h, c, k = 6.626e-27, 2.998e10, 1.381e-16; nu = c / (lam_um * 1e-4)
    return s * nu * (2 * h * nu ** 3 / c ** 2) / np.expm1(h * nu / (k * T))

def fit_star(d):
    opt = d[d.lam_um < 2.5]
    best = None
    for T in np.arange(2600, 10001, 25):
        m = bb_nuFnu(opt.lam_um.values, T, 1.0); w = 1 / (opt.nuFnu.values * opt.err.clip(lower=0.03).values / 1.0857) ** 2
        s = np.sum(w * m * opt.nuFnu.values) / np.sum(w * m * m)
        chi = np.sum(w * (opt.nuFnu.values - s * m) ** 2)
        if best is None or chi < best[0]: best = (chi, T, s)
    return best

def neighbours(ra, dec, sid):
    q = f"""SELECT source_id, phot_g_mean_mag, ruwe, duplicated_source, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
        DISTANCE(POINT(ra,dec),POINT({ra},{dec}))*3600 AS sep FROM gaiadr3.gaia_source
        WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{10/3600})) ORDER BY sep"""
    for k in range(3):
        try: return Gaia.launch_job(q).get_results().to_pandas()
        except Exception as e: print("gaia retry", e); time.sleep(10)
    return pd.DataFrame()

def run(sid):
    r = R.loc[sid]; od = f"followup/{sid}"; os.makedirs(od, exist_ok=True)
    lc = pd.concat([gaia_lc(sid), ztf_lc(r.ra, r.dec), neowise_lc(sid, r.ra, r.dec)], ignore_index=True)
    lc.sort_values(["survey", "band", "mjd"]).to_csv(f"{od}/lightcurve.csv", index=False, float_format="%.5f")
    # colour evolution: Gaia BP-RP per transit (matched within 0.01 d), ZTF g-r nightly pairs
    G = lc[lc.survey == "Gaia"]
    bp = G[G.band == "BP"].set_index(G[G.band == "BP"].mjd.round(2)); rp = G[G.band == "RP"].set_index(G[G.band == "RP"].mjd.round(2))
    gg = G[G.band == "G"].set_index(G[G.band == "G"].mjd.round(2))
    j = bp[["mag"]].join(rp[["mag"]], lsuffix="_bp", rsuffix="_rp", how="inner").join(gg[["mag"]], how="inner")
    j["bp_rp"] = j.mag_bp - j.mag_rp; base_g = np.nanmedian(j.mag); j["dG"] = j.mag - base_g
    dim = j[j.dG > 0.3]; slope = np.nan
    if len(dim) >= 4:
        A = np.vstack([j.dG.values.astype(float), np.ones(len(j))]).T; slope = np.linalg.lstsq(A, j.bp_rp.values.astype(float), rcond=None)[0][0]
    Z = lc[lc.survey == "ZTF"].copy(); Z["night"] = np.floor(Z.mjd).astype(int)
    zg = Z[Z.band == "g"].groupby("night").mag.median(); zr = Z[Z.band == "r"].groupby("night").mag.median()
    zc = pd.concat([zg, zr], axis=1, keys=["g", "r"]).dropna(); zc["g_r"] = zc.g - zc.r
    zslope = np.nan
    if len(zc) >= 6 and (zc.r.max() - zc.r.min()) > 0.5:
        A = np.vstack([(zc.r - zc.r.min()).values.astype(float), np.ones(len(zc))]).T; zslope = np.linalg.lstsq(A, zc.g_r.values.astype(float), rcond=None)[0][0]
    pd.DataFrame(dict(mjd=j.index, dG=j.dG, bp_rp=j.bp_rp)).to_csv(f"{od}/colour_gaia.csv", index=False, float_format="%.5f")
    zc.reset_index().to_csv(f"{od}/colour_ztf.csv", index=False, float_format="%.5f")
    # plot
    fig, ax = plt.subplots(3, 1, figsize=(10, 9), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.4, 1.4]))
    sty = {("Gaia", "G"): ("k", "o", 3), ("Gaia", "BP"): ("tab:blue", ".", 2), ("Gaia", "RP"): ("tab:red", ".", 2),
           ("ZTF", "g"): ("tab:green", "s", 2), ("ZTF", "r"): ("tab:orange", "s", 2), ("ZTF", "i"): ("tab:brown", "s", 2)}
    for (sv, b), (c, mk, ms) in sty.items():
        s = lc[(lc.survey == sv) & (lc.band == b)]
        if len(s): ax[0].plot(s.mjd, s.mag, mk, color=c, ms=ms, alpha=.7, label=f"{sv} {b} (n={len(s)})")
    ax[0].invert_yaxis(); ax[0].set_ylabel("mag"); ax[0].legend(fontsize=7, ncol=3, loc="best")
    ax[0].set_title(f"Gaia DR4 {sid}: max dip {r.depth:.2f} mag (Gaia G {r.ev_depth:.2f}; ZTF {r.ztf_maxdip if pd.notna(r.ztf_maxdip) else float('nan'):.2f}); 24fw-likeness score {r.score:.2f}", fontsize=9)
    for b, c in (("W1", "purple"), ("W2", "magenta")):
        s = lc[(lc.survey == "NEOWISE") & (lc.band == b)]
        if len(s): ax[1].errorbar(s.mjd, s.mag, s.err, fmt="o", color=c, ms=3, label=f"NEOWISE {b}")
    ax[1].invert_yaxis(); ax[1].set_ylabel("W mag")
    if (lc.survey == "NEOWISE").sum() == 0: ax[1].text(0.5, 0.5, "no clean NEOWISE visits (crowding / cc_flags)", transform=ax[1].transAxes, ha="center", fontsize=8)
    else: ax[1].legend(fontsize=7)
    ax[2].plot(j.index, j.bp_rp, "k.", ms=3, label="Gaia BP-RP")
    if len(zc): ax[2].plot(zc.index, zc.g_r, "s", color="tab:green", ms=2, label="ZTF g-r (nightly)")
    ax[2].set_ylabel("colour"); ax[2].set_xlabel("MJD"); ax[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{od}/lightcurve.png", dpi=110); plt.close(fig)
    # SED
    S = sed(r.ra, r.dec, *[float(x) for x in pd.read_csv("catalog/gold_new_dimming_events.csv").set_index("source_id").loc[sid, ["base_g", "phot_g_mean_mag", "phot_g_mean_mag"]]])
    # replace BP/RP with quiescent Gaia medians from epoch data
    S.loc[S.band == "G", "mag"] = np.nanmedian(G[G.band == "G"].mag)
    S.loc[S.band == "BP", "mag"] = np.nanmedian(G[G.band == "BP"].mag); S.loc[S.band == "RP", "mag"] = np.nanmedian(G[G.band == "RP"].mag)
    for b in ("G", "BP", "RP"):
        m = S.band == b; S.loc[m, "fnu_Jy"] = F0[b] * 10 ** (-0.4 * S.loc[m, "mag"]); S.loc[m, "nuFnu"] = S.loc[m, "fnu_Jy"] * 1e-23 * 2.998e14 / S.loc[m, "lam_um"]
    chi, T, s = fit_star(S)
    S["model_nuFnu"] = bb_nuFnu(S.lam_um.values, T, s); S["excess_sigma"] = (S.nuFnu - S.model_nuFnu) / (S.nuFnu * S.err.clip(lower=0.03) / 1.0857)
    S.to_csv(f"{od}/sed.csv", index=False, float_format="%.6g")
    lam = np.logspace(-0.5, 1.5, 300); Lstar = np.trapezoid(bb_nuFnu(lam, T, s) / lam, lam)
    ex = S[(S.lam_um > 3) & (S.excess_sigma > 3)]
    fir = np.nan
    if len(ex): fir = float(np.trapezoid(np.clip((S[S.lam_um > 2].nuFnu - S[S.lam_um > 2].model_nuFnu).values, 0, None) / S[S.lam_um > 2].lam_um.values, S[S.lam_um > 2].lam_um.values) / Lstar)
    fig, a = plt.subplots(figsize=(6, 4))
    a.errorbar(S.lam_um, S.nuFnu, S.nuFnu * S.err.clip(lower=0.03) / 1.0857, fmt="o", ms=4)
    for _, q in S.iterrows(): a.annotate(q.band, (q.lam_um, q.nuFnu), fontsize=6, xytext=(2, 3), textcoords="offset points")
    a.plot(lam, bb_nuFnu(lam, T, s), "k--", lw=.8, label=f"blackbody T={T:.0f} K (fit < 2.5 µm)")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("λ (µm)"); a.set_ylabel("νFν (erg s⁻¹ cm⁻²)"); a.legend(fontsize=7)
    a.set_ylim(S.nuFnu.min() / 5, S.nuFnu.max() * 3); a.set_title(str(sid), fontsize=8)
    fig.tight_layout(); fig.savefig(f"{od}/sed.png", dpi=110); plt.close(fig)
    nb = neighbours(r.ra, r.dec, sid); nb.to_csv(f"{od}/neighbours_gaiadr3.csv", index=False)
    tgt = nb.iloc[0] if len(nb) else None
    others = nb.iloc[1:] if len(nb) else nb
    out = dict(source_id=int(sid), ra=float(r.ra), dec=float(r.dec), rank_score=float(r.score), max_dip_mag=float(r.depth),
               gaia_dip_mag=float(r.ev_depth), ztf_max_dip=None if pd.isna(r.ztf_maxdip) else float(r.ztf_maxdip),
               gaia_event_span_d=float(r.dur_d), n_events=int(r.n_events), quiet_rms=float(r.quiet_rms),
               A_BP_over_A_RP=None if pd.isna(r.A_BP_over_A_RP) else float(r.A_BP_over_A_RP),
               gaia_bprp_slope_per_mag=None if np.isnan(slope) else float(slope), ztf_gr_slope_per_mag_r=None if np.isnan(zslope) else float(zslope),
               M_G=None if pd.isna(r.M_G) else float(r.M_G), bp_rp=float(r.bp_rp), parallax_mas=float(r.parallax),
               sed_bb_T=float(T), ir_excess_bands=list(ex.band), ir_excess_max_sigma=float(S[S.lam_um > 3].excess_sigma.max()) if (S.lam_um > 3).any() else None,
               L_ir_over_L_star_approx=None if np.isnan(fir) else fir,
               ruwe_dr3=None if tgt is None else float(tgt.ruwe), duplicated_source_dr3=None if tgt is None else bool(tgt.duplicated_source),
               ipd_frac_multi_peak=None if tgt is None else float(tgt.ipd_frac_multi_peak),
               n_neighbours_10as=int(len(others)), brightest_neighbour_dG=None if len(others) == 0 or tgt is None else float(others.phot_g_mean_mag.min() - tgt.phot_g_mean_mag),
               brightest_neighbour_sep_as=None if len(others) == 0 else float(others.loc[others.phot_g_mean_mag.idxmin(), 'sep']),
               closest_neighbour_dG=None if len(others) == 0 or tgt is None else float(others.loc[others.sep.idxmin(), 'phot_g_mean_mag'] - tgt.phot_g_mean_mag),
               closest_neighbour_sep_as=None if len(others) == 0 else float(others.sep.min()),
               n_ztf=int((lc.survey == "ZTF").sum()), n_neowise_visits=int((lc.survey == "NEOWISE").sum()), ztf_last_mjd=None if (lc.survey == "ZTF").sum() == 0 else float(lc[lc.survey == "ZTF"].mjd.max()))
    json.dump(out, open(f"{od}/summary.json", "w"), indent=1)
    print(json.dumps(out))

for a in sys.argv[1:]:
    run(int(a)); time.sleep(2)

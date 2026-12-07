"""Stage 5: flags + tiers for strict candidates.

Flags (any -> not Tier 1/2):
  epsl        event starts before t=1730 (BJD-2455197.5), i.e. the Ecliptic Pole Scanning Law /
              commissioning weeks, where we found a strong excess of synchronous 'events'.
  cotemporal  >=3 other refined-sample sources within 2 deg whose strongest event starts AND ends within +-3 d
              (synchronous dimming of unrelated stars = scan/calibration/crowding systematic).
  blend       RUWE > 1.4 or ipd_frac_multi_peak > 10 (resolved/partially resolved neighbour) .
  crowded     (|b|<3 & |l|<30) or (|b|<10 & |l|<20) [bulge], or within 8 deg of LMC / 4 deg of SMC centres.
Tier 2 (Gaia-only, no ZTF coverage) additionally needs G<18, quiet rms<0.02 mag, >=5 visits in event, depth>=0.5.
Known:        a Gaia Science Alert on the source (DR4 science_alerts), SIMBAD otype, VSX type (VizieR B/vsx) or ASAS-SN variable type (II/366) indicates an established class.
IR excess:    AllWISE W1-W2 > 0.3 mag (warm dust) with S/N>5 in both.
ZTF confirm:  sustained dip: nightly-median ZTF mag fainter than baseline+max(0.3,5 sigma) on >=3 consecutive
              observed nights spanning >=5 d (rejects hours-long eclipses), catflags==0, magerr<0.2.
Usage: python classify.py strict_ok.csv events_all.csv gaia_attrs.csv xcheck.csv OUT.csv
"""
import sys, numpy as np, pandas as pd

S = pd.read_csv(sys.argv[1]); E = pd.read_csv(sys.argv[2]); A = pd.read_csv(sys.argv[3]).drop_duplicates("source_id")
import os, json, glob as _g
XD = sys.argv[4]  # xcheck output dir (meta/*.json + ztf/*.csv caches)
rows = []
for f in _g.glob(XD + "/meta/*.json"):
    sid = int(os.path.basename(f)[:-5]); zf = f"{XD}/ztf/{sid}.csv"
    n = {"zg": 0, "zr": 0}
    if os.path.exists(zf) and os.path.getsize(zf) > 10:
        z = pd.read_csv(zf)
        if "filtercode" in z:
            for k in n: n[k] = int(((z.filtercode == k) & (z.catflags == 0)).sum())
    rows.append(dict(source_id=sid, **json.load(open(f)), ztf_n_g=n["zg"], ztf_n_r=n["zr"]))
X = pd.DataFrame(rows); out = sys.argv[5]
S = S[S.source_id.isin(X.source_id)].copy()

# --- co-temporal neighbour test over all refined sources with a detected event
EA = E.merge(A[["source_id", "ra", "dec"]], on="source_id").dropna(subset=["ev_start", "ra"])
EA = EA[(EA.ev_depth > 0.2)]
ra, de, ts, te = np.radians(EA.ra.values), np.radians(EA.dec.values), EA.ev_start.values, EA.ev_end.values
xyz = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
order = np.argsort(ts); cos5 = np.cos(np.radians(2))
ncot = {}
for k, i in enumerate(order):
    lo = np.searchsorted(ts[order], ts[i] - 3); hi = np.searchsorted(ts[order], ts[i] + 3, side="right")
    js = order[lo:hi]; js = js[js != i]
    if len(js): js = js[np.abs(te[js] - te[i]) < 3]  # same start AND same end: synchronous = systematic
    ncot[EA.source_id.values[i]] = int((xyz[js] @ xyz[i] > cos5).sum()) if len(js) else 0
S["n_cotemporal"] = S.source_id.map(ncot).fillna(0).astype(int)

S = S.merge(X, on="source_id", how="left", suffixes=("", "_x"))
S["flag_epsl"] = S.ev_start < 1730
S["flag_cotemporal"] = S.n_cotemporal >= 3
S["flag_blend"] = (S.ruwe > 1.4) | (S.ipd_frac_multi_peak > 10)
lmc = np.hypot((S.ra - 80.9) * np.cos(np.radians(-69.75)), S.dec + 69.75) < 8
smc = np.hypot((S.ra - 13.2) * np.cos(np.radians(-72.8)), S.dec + 72.8) < 4
lw = ((S.l + 180) % 360) - 180
S["flag_crowded"] = ((S.b.abs() < 3) & (lw.abs() < 30)) | ((S.b.abs() < 10) & (lw.abs() < 20)) | lmc | smc
S["any_flag"] = S[["flag_epsl", "flag_cotemporal", "flag_blend", "flag_crowded"]].any(axis=1)

KNOWN_OT = ("EB*", "Y*O", "Y*?", "TT*", "Or*", "Ae*", "Em*", "Be*", "LP*", "Mi*", "C*", "S*", "RC*", "RCB",
            "Ce*", "RR*", "CV*", "No*", "BY*", "RS*", "WR*", "PN", "QSO", "AGN", "G", "SB*", "El*", "Pu*", "sg*",
            "s*r", "AB*", "HB*", "V*?", "Ir*", "bL*", "WD*", "Sy*", "dS*", "gD*", "Ro*", "**", "SN*", "SN", "GiG", "GiC", "BiC", "EmG", "Sy1", "Sy2", "Bla", "BLL", "rG", "LSB", "IG", "PaG", "SBG", "H2G", "bCG", "LIN", "AG?", "Q?", "G?", "SN?", "ClG")
GENERIC_VSX = ("", "VAR", "MISC", "RS", "nan")  # 'RS' here = Gaia DR3 automated rotation label, weak
S["simbad_otype"] = S.simbad_otype.fillna("").astype(str)
S["vsx_type"] = S.vsx_type.fillna("").astype(str)
S["asassn_type"] = S.get("asassn_type", pd.Series("", index=S.index)).fillna("").astype(str)
_al = pd.read_parquet(os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "alerts", "ScienceAlerts_001.parquet"))
_mx = pd.read_parquet(os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "alerts", "AlertsMixedinSourceids_001.parquet"))
_amap = dict(zip(_al.source_id, _al.name)); _amap.update({m: "mixed-in:" + str(a) for a, m in zip(_mx.alert_source_id, _mx.mixed_in_source_id)})
S["gaia_alert"] = S.source_id.map(_amap).fillna("")
S["known"] = (S.gaia_alert != "") | S.simbad_otype.isin(KNOWN_OT) | ~S.vsx_type.str.strip().isin(GENERIC_VSX) | ~S.asassn_type.str.strip().isin(("", "VAR", "nan"))
S["ir_excess"] = ((S.aw_w1mpro - S.aw_w2mpro) > 0.3) & (S.aw_w1snr > 5) & (S.aw_w2snr > 5)
S["ztf_cov"] = (S.ztf_n_g.fillna(0) + S.ztf_n_r.fillna(0)) > 40
import os
def ztf_stats(sid, d=XD):
    f = f"{d}/ztf/{sid}.csv"
    res = dict(ztf_ndip=0, ztf_nights_dip=0, ztf_maxdip=np.nan, ztf_sig=np.nan, ztf_last_mjd=np.nan, ztf_dip_bands="")
    if not os.path.exists(f) or os.path.getsize(f) < 10: return res
    z = pd.read_csv(f)
    if "mjd" not in z: return res
    z = z[(z.catflags == 0) & (z.magerr < 0.2)]
    bands = []
    for fid in ("zg", "zr", "zi"):
        s = z[z.filtercode == fid]
        if len(s) < 30: continue
        m = s.mag.values; q = np.quantile(m, 0.5); b = m[m <= q]; base = np.median(b)
        sig = 1.4826 * np.median(np.abs(b - base)) + 0.01
        thr = max(0.3, 5 * sig); dip = m > base + thr
        # nightly medians; sustained dip = >=3 consecutive observed nights dimmed spanning >=5 d
        nt = pd.DataFrame(dict(n=np.floor(s.mjd.values), m=m)).groupby("n").m.median()
        dn = (nt.values > base + thr); nn = nt.index.values
        best_n, best_span, k = 0, 0.0, 0
        while k < len(dn):
            if dn[k]:
                j = k
                while j + 1 < len(dn) and dn[j + 1]: j += 1
                if j - k + 1 > best_n or (nn[j] - nn[k]) > best_span:
                    best_n = max(best_n, j - k + 1); best_span = max(best_span, nn[j] - nn[k])
                k = j + 1
            else:
                k += 1
        nights = len(np.unique(np.floor(s.mjd.values[dip])))
        res["ztf_run_nights_" + fid] = best_n; res["ztf_run_span_" + fid] = best_span
        if best_n >= 3 and best_span >= 5:
            bands.append(fid); res["ztf_ndip"] += int(dip.sum()); res["ztf_nights_dip"] = max(res["ztf_nights_dip"], nights)
            res["ztf_maxdip"] = np.nanmax([res["ztf_maxdip"], float(np.max(m - base))]); res["ztf_sig"] = sig
            res["ztf_last_mjd"] = np.nanmax([res["ztf_last_mjd"], float(s.mjd.values[dip].max())])
    res["ztf_dip_bands"] = ",".join(bands)
    return res
Z = pd.DataFrame([dict(source_id=s, **ztf_stats(s)) for s in S.source_id])
S = S.merge(Z, on="source_id", how="left")
# confirmed if a sustained (>=3 consecutive observed nights, >=5 d) dip is seen in any ZTF band
S["ztf_confirm"] = S.ztf_dip_bands.fillna("").str.len() > 0
deep = S.ev_depth >= 0.4
S["tier"] = np.select(
    [~S.flag_blend & ~S.flag_crowded & ~S.known & deep & S.ztf_confirm,  # independent ZTF dimming overrides Gaia-systematics flags
     ~S.any_flag & ~S.known & (S.ev_depth >= 0.5) & ~S.ztf_cov & (S.phot_g_mean_mag < 18) & (S.quiet_rms < 0.02) & (S.ev_nvisits >= 5),
     ~S.any_flag & ~S.known & deep & S.ztf_cov & ~S.ztf_confirm,
     ~S.any_flag & S.known],
    ["1_new_ztf_confirmed", "2_new_gaia_only", "3_new_ztf_quiet_after", "K_known_class"], "X_flagged_or_shallow")
S.to_csv(out, index=False)
print(S.tier.value_counts().to_string())
print("flags:", {c: int(S[c].sum()) for c in ["flag_epsl", "flag_cotemporal", "flag_blend", "flag_crowded", "known", "ir_excess"]})

"""Stage 2 (halo wide binaries): comoving-pair search among DR4 halo-velocity stars, with a chance-alignment control.

Pairs (after El-Badry, Rix & Heintz 2021):
  * angular separation theta such that projected separation s = theta * d1 < 1 pc (d1 = distance of the brighter star),
  * parallaxes consistent: |plx1 - plx2| < 3 sqrt(err1^2 + err2^2),
  * proper-motion difference consistent with a bound orbit: dmu < dmu_orb + 2 sigma_dmu, where
    dmu_orb = 0.44 mas/yr * plx^1.5 * (theta/arcsec)^-0.5 (Keplerian, total mass ~5 Msun, El-Badry+21 eq. 4),
  * both stars have plx/err > 5 and v_t > 180 km/s (stage 1). The halo sample uses v_t(pair mean) > 200 or > 250 km/s.
Chance-alignment control: the same search between the catalogue and a copy whose positions are shifted by +0.5 deg in
declination (and RA-wrapped). Pairs found there are pure chance alignments, giving the contamination as a function of s.
Usage: python pairs.py OUTPREFIX halo_*.parquet
"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree

pref, files = sys.argv[1], sys.argv[2:]
D = pd.concat([pd.read_parquet(f) for f in files]).drop_duplicates("source_id").reset_index(drop=True)
D["plx"] = D.parallax - D.tentative_parallax_bias.fillna(0)
D["pm"] = np.hypot(D.pmra, D.pmdec); D["vt"] = 4.74047 * D.pm / D.plx
print("halo-velocity stars:", len(D), flush=True)
# globular-cluster mask (Harris 2010, VII/202): drop stars within 1.5 deg of any cluster centre
import os
gcf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "harris_gc.tsv")
G = pd.read_csv(gcf, sep="\t", header=None, names=["id", "ra", "dec"], comment="#")
def _xyz(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
_t = cKDTree(_xyz(G.ra, G.dec))
near = _t.query_ball_point(_xyz(D.ra.values, D.dec.values), 2 * np.sin(np.radians(1.5) / 2))
D = D[np.array([len(x) == 0 for x in near])].reset_index(drop=True)
print("after globular-cluster mask:", len(D), flush=True)

def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]

def search(A, B, same):
    # max angle: 1 pc at the largest distance considered -> use per-pair check; global cap from min parallax
    tB = cKDTree(xyz(B.ra.values, B.dec.values))
    PA = xyz(A.ra.values, A.dec.values)
    # cap: 1 pc at plx -> theta[arcsec] = 206265 * plx[mas]/1000 ; plx<=max -> cap at max plx in A
    th_cap = np.radians(206265.0 * np.maximum(A.plx.values, 0) / 1000.0 / 3600.0)
    res = tB.query_ball_point(PA, 2 * np.sin(th_cap / 2), workers=2)
    I = np.repeat(np.arange(len(A)), [len(x) for x in res]); J = np.fromiter((j for x in res for j in x), dtype=np.int64, count=len(I))
    keep = (J > I) if same else np.ones(len(I), bool)
    rows = list(zip(I[keep], J[keep]))
    if not rows: return pd.DataFrame()
    I, J = np.array(rows).T
    a, b = A.iloc[I].reset_index(drop=True), B.iloc[J].reset_index(drop=True)
    cosang = np.clip(np.sum(xyz(a.ra.values, a.dec.values) * xyz(b.ra.values, b.dec.values), axis=1), -1, 1)
    theta = np.degrees(np.arccos(cosang)) * 3600.0
    bright = np.where(a.phot_g_mean_mag <= b.phot_g_mean_mag, a.plx, b.plx)
    s_au = theta * 1000.0 / bright                   # arcsec * pc  -> au
    dplx_ok = np.abs(a.plx - b.plx) < 3 * np.hypot(a.parallax_error, b.parallax_error)
    dmu = np.hypot(a.pmra - b.pmra, a.pmdec - b.pmdec)
    sig_dmu = np.sqrt(a.pmra_error ** 2 + b.pmra_error ** 2 + a.pmdec_error ** 2 + b.pmdec_error ** 2)
    dmu_orb = 0.44 * bright ** 1.5 * np.maximum(theta, 1e-3) ** -0.5
    ok = dplx_ok & (dmu < dmu_orb + 2 * sig_dmu) & (s_au < 206265) & (theta > 0.5)
    P = pd.DataFrame(dict(source_id1=a.source_id, source_id2=b.source_id, theta_arcsec=theta, s_au=s_au,
                          plx1=a.plx, plx2=b.plx, plx_err1=a.parallax_error, plx_err2=b.parallax_error,
                          g1=a.phot_g_mean_mag, g2=b.phot_g_mean_mag, bprp1=a.bp_rp, bprp2=b.bp_rp,
                          vt1=a.vt, vt2=b.vt, dmu=dmu, dmu_orb=dmu_orb, sig_dmu=sig_dmu, ra1=a.ra, dec1=a.dec,
                          ruwe1=a.ruwe, ruwe2=b.ruwe, rv1=a.radial_velocity, rv2=b.radial_velocity,
                          rv_err1=a.radial_velocity_error, rv_err2=b.radial_velocity_error))[ok.values]
    P["vt_mean"] = 0.5 * (P.vt1 + P.vt2)
    return P

def isolate(P):
    # El-Badry+21 isolation: keep pairs whose components each appear in exactly one candidate pair
    ids = pd.concat([P.source_id1, P.source_id2]).value_counts()
    return P[(P.source_id1.map(ids) == 1) & (P.source_id2.map(ids) == 1)]
P0 = search(D, D, True)
P = isolate(P0)
print("pairs before/after isolation:", len(P0), len(P), flush=True)
P.to_parquet(pref + "_pairs.parquet")
S = D.copy(); S["dec"] = S.dec + 0.5
flip = S.dec > 90; S.loc[flip, "dec"] = 180 - S.loc[flip, "dec"]; S.loc[flip, "ra"] = (S.loc[flip, "ra"] + 180) % 360
C = isolate(search(D, S, False))
C.to_parquet(pref + "_chance.parquet")
for vcut in (200, 250):
    p, c = P[P.vt_mean > vcut], C[C.vt_mean > vcut]
    bins = [50, 300, 1000, 3000, 1e4, 3e4, 1e5, 2.1e5]
    hp, _ = np.histogram(p.s_au, bins); hc, _ = np.histogram(c.s_au, bins)
    print(f"v_t>{vcut}: pairs {len(p)}, chance-control {len(c)}")
    for lo, hi, n1, n2 in zip(bins[:-1], bins[1:], hp, hc):
        print(f"   s {lo:>7.0f}-{hi:>7.0f} au: pairs {n1:5d}  chance {n2:5d}  contamination {n2 / max(n1, 1):.2f}")

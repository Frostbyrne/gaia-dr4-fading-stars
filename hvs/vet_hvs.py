"""Stage 2 (HVS): quality cuts, Monte Carlo unbound probability, and Galactic-Centre traceback for DR4 high-velocity stars.

Quality cuts (kill spurious high-velocity solutions):
  parallax_over_error > 5 (after tentative_parallax_bias correction), RUWE < 1.4, ipd_frac_multi_peak <= 5,
  ipd_gof_harmonic_amplitude < 0.1, rv_nb_transits >= 8, rv_renormalised_gof < 4 (when available),
  rv_single_outlier_probability < 0.1 (when available), not rv_assumed_sb2, radial_velocity_error < 20 km/s.
Monte Carlo: 2000 draws per star from the correlated (parallax, pmra, pmdec) Gaussian plus an RV Gaussian; the solar
  parameters are fixed (R0 = 8.122 kpc, z = 20.8 pc, v_sun = (12.9, 245.6, 7.78) km/s). Escape speed comes from the
  McMillan (2017) potential at each draw's (R, z): v_esc = sqrt(-2 Phi). P_unb = fraction of draws with v_GC > v_esc.
GC traceback: galpy orbit integration back 300 Myr for 200 draws; r_min = minimum Galactocentric radius;
  P_GC = fraction of draws with r_min < 1 kpc.
Usage: python vet_hvs.py OUT.csv hvs_*.parquet
"""
import sys, glob, numpy as np, pandas as pd
import astropy.units as u, astropy.coordinates as coord
from galpy.potential.mwpotentials import McMillan17
from galpy.potential import evaluatePotentials
from galpy.orbit import Orbit

out, files = sys.argv[1], sys.argv[2:]
D = pd.concat([pd.read_parquet(f) for f in files]).drop_duplicates("source_id")
n0 = len(D)
plx = D.parallax - D.tentative_parallax_bias.fillna(0)
q = (plx / D.parallax_error > 5) & (D.ruwe < 1.4) & (D.ipd_frac_multi_peak.fillna(0) <= 5) & \
    (D.ipd_gof_harmonic_amplitude.fillna(0) < 0.1) & (D.rv_nb_transits >= 8) & (D.radial_velocity_error < 20)
if "rv_renormalised_gof" in D: q &= ~(D.rv_renormalised_gof > 4)
if "rv_single_outlier_probability" in D: q &= ~(D.rv_single_outlier_probability > 0.1)
if "rv_assumed_sb2" in D: q &= ~(D.rv_assumed_sb2.fillna(False).astype(bool))
Q = D[q & (D.v_gc > 400)].copy()
print("stage1", n0, "-> quality & v>400:", len(Q), flush=True)

gc = coord.Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc,
                          galcen_v_sun=coord.CartesianDifferential([12.9, 245.6, 7.78] * u.km / u.s))
ro, vo = 8.21, 233.1  # McMillan17 natural units in galpy
rng = np.random.default_rng(42)
rows = []
for r in Q.itertuples():
    n = 2000
    C = np.diag([r.parallax_error ** 2, r.pmra_error ** 2, r.pmdec_error ** 2])
    C[0, 1] = C[1, 0] = r.parallax_pmra_corr * r.parallax_error * r.pmra_error
    C[0, 2] = C[2, 0] = r.parallax_pmdec_corr * r.parallax_error * r.pmdec_error
    C[1, 2] = C[2, 1] = r.pmra_pmdec_corr * r.pmra_error * r.pmdec_error
    s = rng.multivariate_normal([r.parallax - (r.tentative_parallax_bias if pd.notna(r.tentative_parallax_bias) else 0), r.pmra, r.pmdec], C, n)
    ok = s[:, 0] > 0; s = s[ok]; rv = rng.normal(r.radial_velocity, r.radial_velocity_error, len(s))
    c = coord.SkyCoord(ra=np.full(len(s), r.ra) * u.deg, dec=np.full(len(s), r.dec) * u.deg, distance=(1 / s[:, 0]) * u.kpc,
                       pm_ra_cosdec=s[:, 1] * u.mas / u.yr, pm_dec=s[:, 2] * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(gc)
    v = np.sqrt(c.v_x ** 2 + c.v_y ** 2 + c.v_z ** 2).to(u.km / u.s).value
    R = np.sqrt(c.x ** 2 + c.y ** 2).to(u.kpc).value; z = c.z.to(u.kpc).value
    vesc = np.sqrt(-2 * evaluatePotentials(McMillan17, R / ro, z / ro)) * vo
    rr = np.sqrt(R ** 2 + z ** 2)
    # radial-outward fraction of velocity (GC-ejection kinematic signature)
    cos_out = (c.x * c.v_x + c.y * c.v_y + c.z * c.v_z).value / (rr * v)
    res = dict(source_id=r.source_id, n_mc=len(s), v_med=np.median(v), v_lo=np.percentile(v, 16), v_hi=np.percentile(v, 84),
               vesc_med=np.median(vesc), P_unb=float(np.mean(v > vesc)), r_med=np.median(rr), d_med=np.median(1 / s[:, 0]),
               cos_out_med=np.median(cos_out))
    if res["v_med"] > 450:
        k = rng.choice(len(s), min(200, len(s)), replace=False)
        o = Orbit(c[k]); ts = np.linspace(0, -0.3, 301) * u.Gyr
        o.integrate(ts, McMillan17)
        rmin = np.min(np.sqrt(o.R(ts) ** 2 + o.z(ts) ** 2), axis=1)
        res.update(rmin_med=float(np.median(rmin)), P_GC=float(np.mean(rmin < 1.0)))
    rows.append(res)
V = Q.merge(pd.DataFrame(rows), on="source_id")
V.sort_values("P_unb", ascending=False).to_csv(out, index=False)
print("vetted", len(V), "| P_unb>0.5:", int((V.P_unb > 0.5).sum()), "| P_unb>0.9:", int((V.P_unb > 0.9).sum()),
      "| P_GC>0.5:", int((V.P_GC.fillna(0) > 0.5).sum()))

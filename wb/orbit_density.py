"""Orbit-averaged dark-matter density enhancement for halo wide binaries with radial velocities.
For each pair: mean proper motion, mean parallax, and the available RV (mean if both). Integrate 2 Gyr in McMillan17;
<rho_DM> = time-average of the NFW halo component's density along the orbit; enhancement = <rho_DM> / rho_DM(Sun)."""
import numpy as np, pandas as pd, astropy.units as u, astropy.coordinates as coord
from galpy.potential.mwpotentials import McMillan17
from galpy.potential import evaluateDensities
from galpy.orbit import Orbit
P = pd.read_parquet("data/wb/wb_out_pairs.parquet"); P = P[(P.vt_mean > 200) & (P.rv1.notna() | P.rv2.notna())]
A = pd.read_csv("data/wb/rvpair_attrs.csv").set_index("source_id")
a1, a2 = A.loc[P.source_id1], A.loc[P.source_id2]
pmra = 0.5 * (a1.pmra.values + a2.pmra.values); pmdec = 0.5 * (a1.pmdec.values + a2.pmdec.values)
plx = 0.5 * (a1.parallax.values + a2.parallax.values)
rv = np.where(P.rv1.notna() & P.rv2.notna(), 0.5 * (P.rv1 + P.rv2), np.where(P.rv1.notna(), P.rv1, P.rv2))
c = coord.SkyCoord(ra=a1.ra.values * u.deg, dec=a1.dec.values * u.deg, distance=(1 / plx) * u.kpc,
                   pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr, radial_velocity=rv * u.km / u.s)
o = Orbit(c, ro=8.21, vo=233.1, zo=0.0208, solarmotion=[-12.9, 245.6 - 233.1, 7.78])
ts = np.linspace(0, -2.0, 2001) * u.Gyr
o.integrate(ts, McMillan17)
halo = McMillan17[1]
R, z = o.R(ts) / 8.21, o.z(ts) / 8.21
rho = evaluateDensities(halo, R, z)
rho_sun = evaluateDensities(halo, 1.0, 0.0)
enh = rho.mean(axis=1) / rho_sun
out = P[["source_id1", "source_id2", "s_au", "vt_mean"]].assign(rho_enh=enh, rperi=o.rperi(), rap=o.rap(), e=o.e())
out.to_csv("catalog/halo_wb_orbit_density.csv", index=False)
print("pairs", len(out)); print(out.rho_enh.describe(percentiles=[.1, .25, .5, .75, .9]).round(3).to_string())
print("median rperi, rap (kpc):", np.median(out.rperi), np.median(out.rap))

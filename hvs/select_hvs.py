"""Stage 1 (HVS): stream Gaia DR4 gaia_source_with_rv bulk files, compute Galactocentric 3D velocities (point estimates,
1/parallax distances after subtracting DR4 tentative_parallax_bias where available), keep v_GC > 350 km/s with loose
quality cuts. Usage: python select_hvs.py SIZES SHARD NSHARDS OUT.parquet"""
import sys, io, time, urllib.request, numpy as np, pyarrow.parquet as pq, pandas as pd
import astropy.units as u, astropy.coordinates as coord
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSourceWithRv/"
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
files = [l.split()[0][2:] for l in open(sizes) if l.strip()][shard::nsh]
COLS = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "parallax_over_error", "tentative_parallax_bias",
        "pmra", "pmra_error", "pmdec", "pmdec_error", "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr",
        "ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "phot_g_mean_mag", "bp_rp",
        "radial_velocity", "radial_velocity_error", "rv_nb_transits", "rv_renormalised_gof", "rv_single_outlier_probability",
        "rv_assumed_sb2", "radial_velocity_origin", "teff", "logg", "distance_gspphot", "rv_expected_sig_to_noise"]
gc = coord.Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc,
                          galcen_v_sun=coord.CartesianDifferential([12.9, 245.6, 7.78] * u.km / u.s))
def get(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url, timeout=300) as r: return r.read()
        except Exception as e: print("retry", e, flush=True); time.sleep(10 * (k + 1))
keep, nin = [], 0
for i, f in enumerate(files):
    t = pq.read_table(io.BytesIO(get(BASE + f)))
    cols = [c for c in COLS if c in t.column_names]
    d = t.select(cols).to_pandas(); nin += len(d)
    d = d[(d.parallax_over_error > 3) & d.radial_velocity.notna() & (d.rv_nb_transits >= 4)]
    if not len(d): continue
    plx = d.parallax - d.tentative_parallax_bias.fillna(0) if "tentative_parallax_bias" in d else d.parallax
    d = d[plx > 0]; plx = plx[plx > 0]
    c = coord.SkyCoord(ra=d.ra.values * u.deg, dec=d.dec.values * u.deg, distance=(1 / plx.values) * u.kpc,
                       pm_ra_cosdec=d.pmra.values * u.mas / u.yr, pm_dec=d.pmdec.values * u.mas / u.yr,
                       radial_velocity=d.radial_velocity.values * u.km / u.s).transform_to(gc)
    v = np.sqrt(c.v_x ** 2 + c.v_y ** 2 + c.v_z ** 2).to(u.km / u.s).value
    r = np.sqrt(c.x ** 2 + c.y ** 2 + c.z ** 2).to(u.kpc).value
    d = d.assign(v_gc=v, r_gc=r, vx=c.v_x.value, vy=c.v_y.value, vz=c.v_z.value, x=c.x.to(u.kpc).value,
                 y=c.y.to(u.kpc).value, z=c.z.to(u.kpc).value)
    keep.append(d[d.v_gc > 350]); print(i, len(files), f, len(t), int((d.v_gc > 350).sum()), flush=True)
R = pd.concat(keep) if keep else pd.DataFrame()
R.to_parquet(out); print("TOTAL in", nin, "kept", len(R))

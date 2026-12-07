"""Per-event extinction law from simultaneous Gaia transits: slope of dBP vs dRP (and dBP, dRP vs dG) through the origin,
using epochs with dG > 0.15 mag; bootstrap errors. Reference: Gaia passband extinction coefficients for diffuse ISM
(R_V=3.1; Riello+2021 / Fitzpatrick 2019) give A_BP/A_RP ~ 1.75 (blue stars) to ~1.55 (red stars) (Casagrande & VandenBerg 2018: 3.374/2.035 = 1.66 for solar-type); grey extinction gives 1.0."""
import sys, glob, numpy as np, pandas as pd
G = pd.read_csv(sys.argv[1]); lc = pd.concat([pd.read_parquet(f) for f in glob.glob(sys.argv[2])])
lc = lc[lc.source_id.isin(G.source_id)]
rng = np.random.default_rng(1); out = []
def m(f, zp): f = np.asarray(f, float); return np.where(f > 0, zp - 2.5 * np.log10(np.where(f > 0, f, 1)), np.nan)
for sid, d in lc.groupby("source_id"):
    g, bp, rp = m(d.g_flux, 25.69), m(d.bp_flux, 25.34), m(d.rp_flux, 24.76)
    ok = np.isfinite(g) & np.isfinite(bp) & np.isfinite(rp)
    g, bp, rp = g[ok], bp[ok], rp[ok]
    if len(g) < 20: continue
    base = lambda x: np.median(x[x <= np.quantile(x, 0.35)])
    dg, db, dr = g - base(g), bp - base(bp), rp - base(rp)
    s = dg > 0.15
    if s.sum() < 3: continue
    slope = lambda x, y: np.sum(x * y) / np.sum(x * x)
    k = slope(dr[s], db[s]); idx = np.where(s)[0]
    bs = [slope(dr[i], db[i]) for i in (rng.choice(idx, len(idx)) for _ in range(500))]
    out.append(dict(source_id=sid, n_dim=int(s.sum()), A_BP_over_A_RP=k, err=np.std(bs),
                    A_BP_over_A_G=slope(dg[s], db[s]), A_RP_over_A_G=slope(dg[s], dr[s]), max_dG=float(dg.max())))
E = pd.DataFrame(out).merge(G[["source_id", "bp_rp", "grade", "ir_excess", "morph"]], on="source_id")
# ISM expectation interpolated in intrinsic colour (approx.): 1.75 at BP-RP=0.5 -> 1.55 at 2.5
E["ism_expect"] = np.interp(E.bp_rp, [0.5, 2.5], [1.75, 1.55])  # Casagrande & VandenBerg 2018: R_BP/R_RP ~ 1.66 for solar-type stars
E["law"] = np.where(E.A_BP_over_A_RP < 1.3, "grey (large grains / opaque body)", np.where(E.A_BP_over_A_RP > E.ism_expect - 0.2, "ISM-like small grains", "intermediate"))
E.to_csv(sys.argv[3], index=False)
print(E.law.value_counts().to_string()); print(E.sort_values("A_BP_over_A_RP")[["source_id","grade","bp_rp","n_dim","max_dG","A_BP_over_A_RP","err","law"]].to_string())

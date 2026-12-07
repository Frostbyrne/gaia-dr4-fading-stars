"""Stage 3 (halo wide binaries): first-pass constraint on compact dark matter (MACHOs) from the DR4 halo
wide-binary separation distribution.

Model (analytic, after Bahcall, Hut & Tremaine 1985 and Binney & Tremaine 2008, sec. 8.2):
  * The halo's local dark-matter density is rho_DM = 0.0105 Msun/pc^3 (~0.4 GeV/cm^3). A fraction f is in compact objects
    of mass M. The relative velocity is sigma_rel = 300 km/s (halo binaries move through the halo). The binary mass
    is m_b = 1.2 Msun (two old ~0.6 Msun stars) and the exposure time is T = 10 Gyr.
  * Disruption time for semi-major axis a:
      diffusive (M < M_crit):     t_d = 0.07 sigma_rel m_b / (G f rho M a)   [impulse-approximation energy diffusion]
      catastrophic (M >= M_crit): t_d = 0.023 sqrt(G m_b) / (G f rho a^1.5)
      M_crit = 3 sigma_rel sqrt(m_b a / G)          (BT08 eqs. 8.63-8.66; Coulomb log ~ 1)
    survival S(a) = exp(-T / t_d(a)).
  * Projection: the intrinsic a-distribution (power law x survival, a < 3 pc) is forward-modelled into projected s with
    a Monte Carlo kernel (thermal eccentricities, random orientation and orbital phase).
  * Intrinsic distribution dN/ds ~ s^-alpha between s_min and s_max = 1 pc; alpha is a free nuisance parameter,
    anchored by close pairs (s < 3000 au) that are immune to disruption over the whole scanned grid.
  * Data: observed pair counts in log-s bins minus the chance-alignment control (Poisson likelihood with the control
    counts as known background).
  * Exclusion: profile likelihood ratio vs f = 0 (Wilks, 1 dof): 2 dlnL > 3.84 excludes (M, f) at 95%.
Robustness: repeat after removing the 1, 3 and 10 widest pairs (the Quinn et al. 2009 single-pair sensitivity).
Usage: python macho.py pairs.parquet chance.parquet VTCUT OUTPREFIX [RHO_ENHANCEMENT]
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize_scalar

P = pd.read_parquet(sys.argv[1]); C = pd.read_parquet(sys.argv[2]); vcut = float(sys.argv[3]); pref = sys.argv[4]
P, C = P[P.vt_mean > vcut], C[C.vt_mean > vcut]
G = 4.30091e-3        # pc (km/s)^2 / Msun
AU = 1 / 206265.0     # pc
ENH = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0   # orbit-averaged DM density / local
rho, sig, mb, T = 0.0105 * ENH, 300.0, 1.2, 10e9 * 3.156e7 / 3.0857e13   # T in pc/(km/s): 1 pc/(km/s) = 0.978 Myr
edges = np.logspace(np.log10(100), np.log10(206265), 19)
ctr = np.sqrt(edges[:-1] * edges[1:])
AMAX = 3 * 206265.0                     # intrinsic a cut-off (~Galactic tidal radius, 3 pc)
aed = np.logspace(np.log10(50), np.log10(AMAX), 81); actr = np.sqrt(aed[:-1] * aed[1:])
_r = np.random.default_rng(7)
def _proj(n):
    e = np.sqrt(_r.random(n)); Mn = _r.random(n) * 2 * np.pi; E = Mn.copy()
    for _ in range(30): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    rr = 1 - e * np.cos(E); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    w = _r.random(n) * 2 * np.pi; ci = _r.random(n) * 2 - 1
    return np.hypot(rr * np.cos(nu + w), rr * np.sin(nu + w) * ci)
_X = _proj(40000)
K = np.array([np.histogram(a * _X, edges)[0] / len(_X) for a in actr]).T    # (n_s_bins, n_a_bins)

def survival(a_au, M, f):
    if f <= 0: return np.ones_like(a_au)
    a = a_au * AU
    mcrit = 3 * sig * np.sqrt(mb * a / G)
    td_diff = 0.07 * sig * mb / (G * f * rho * M * a)
    td_cat = 0.023 * np.sqrt(G * mb) / (G * f * rho * a ** 1.5)
    td = np.where(M < mcrit, td_diff, td_cat)
    return np.exp(-T / td)

def counts(df, w=1.0):
    return w * np.histogram(df.s_au, edges)[0].astype(float)

def nll(obs, bkg, M, f):
    S = survival(actr, M, f)
    def inner(alpha):
        wa = (aed[1:] ** (1 - alpha) - aed[:-1] ** (1 - alpha)) / (1 - alpha) * S
        shape = K @ wa
        # normalise to the observed excess in the protected inner bins (s < 3000 au)
        inn = ctr < 3000
        A = max(obs[inn].sum() - bkg[inn].sum(), 1) / max(shape[inn].sum(), 1e-30)
        mu = A * shape + bkg + 1e-9
        return np.sum(mu - obs * np.log(mu))
    r = minimize_scalar(inner, bounds=(0.3, 2.5), method="bounded")
    return r.fun, r.x

def scan(Pd):
    obs, bkg = counts(Pd), counts(C, 0.5)  # control counts ordered pairs -> x0.5
    n0, a0 = nll(obs, bkg, 1.0, 0.0)
    Ms = np.logspace(0, 4, 25); fs = np.logspace(-3, 0, 31)
    lim = []
    for M in Ms:
        ns = np.array([nll(obs, bkg, M, f)[0] for f in fs])
        best = min(ns.min(), n0)          # profile over f (incl. f=0)
        ib = int(np.argmin(np.r_[n0, ns]))
        fl = np.nan
        for f, n in zip(fs, ns):
            if f > (0 if ib == 0 else fs[ib - 1]) and 2 * (n - best) > 3.84: fl = f; break
        lim.append(fl)
    return pd.DataFrame(dict(M_msun=Ms, f_max_95=lim)), a0, obs, bkg

out = {}
base, a0, obs, bkg = scan(P)
print(f"v_t>{vcut}: {len(P)} pairs, {len(C)} chance-control; best-fit alpha (f=0) = {a0:.2f}")
print("bins (au, observed, chance):"); [print(f"  {c:9.0f} {int(o):5d} {int(b):4d}") for c, o, b in zip(ctr, obs, bkg)]
res = base.rename(columns={"f_max_95": "f95_all"})
for k in (1, 3, 10):
    Pk = P.sort_values("s_au").iloc[:-k] if len(P) > k else P
    r, _, _, _ = scan(Pk); res[f"f95_drop{k}widest"] = r.f_max_95.values
res.to_csv(f"{pref}_macho_vt{int(vcut)}_enh{ENH:g}.csv", index=False)
print(res.round(4).to_string())

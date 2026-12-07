"""Coverage test of macho.py on mock halo wide-binary samples.
Mock: semi-major axes a ~ a^-alpha (alpha = 1.3) from 100 au to 1 pc; projected s = a * x, where x is drawn from the
projection factor for thermal eccentricities and random orientations (Monte Carlo); survival is applied with the same
analytic t_d for the injected (M, f); a chance background follows the observed control shape, scaled to Nbkg.
For each injected truth we count how often the 95% procedure EXCLUDES the truth (should be <= ~5%), and how often it
excludes f=1 at that M (power).
Usage: python mock_test.py NPAIRS NMOCK
"""
import sys, numpy as np, pandas as pd, importlib.util, types
N, NM = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(1)
src = open(__file__.replace("mock_test.py", "macho.py")).read()
head = src.split("out = {}")[0].replace("P = pd.read_parquet(sys.argv[1]); C = pd.read_parquet(sys.argv[2]); vcut = float(sys.argv[3]); pref = sys.argv[4]\nP, C = P[P.vt_mean > vcut], C[C.vt_mean > vcut]", "P = C = None")
m = types.ModuleType("m"); exec(head, m.__dict__)

# projection factor s/a for thermal e, random orientation and phase
def proj(n):
    e = np.sqrt(rng.random(n)); Mn = rng.random(n) * 2 * np.pi
    E = Mn.copy()
    for _ in range(30): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    r = 1 - e * np.cos(E); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    w = rng.random(n) * 2 * np.pi; ci = rng.random(n) * 2 - 1
    x = r * np.cos(nu + w); y = r * np.sin(nu + w) * ci
    return np.hypot(x, y)

def mock(Mtrue, ftrue):
    lo, hi = 50.0, 3 * 206265.0
    a = (lo ** (1 - 1.3) + rng.random(6 * N) * (hi ** (1 - 1.3) - lo ** (1 - 1.3))) ** (1 / (1 - 1.3))
    keep = rng.random(len(a)) < m.survival(a, Mtrue, ftrue)
    s = (a * proj(len(a)))[keep]; s = s[(s > 100) & (s < 206265)][:N]
    bkg = np.exp(rng.uniform(np.log(5e4), np.log(206265), rng.poisson(60)))     # chance pairs, widest bins
    ctrl = np.exp(rng.uniform(np.log(5e4), np.log(206265), rng.poisson(120)))   # control (ordered, x2)
    return pd.DataFrame(dict(s_au=np.r_[s, bkg])), pd.DataFrame(dict(s_au=ctrl))

rows = []
for Mt, ft in [(1000.0, 0.0), (3000.0, 0.0), (3000.0, 0.2), (10000.0, 0.05)]:
    excl_truth = excl_f1 = 0
    for k in range(NM):
        Pm, Cm = mock(Mt, ft)
        m.C = Cm
        obs, bkg = m.counts(Pm), m.counts(Cm, 0.5)
        n0, _ = m.nll(obs, bkg, 1.0, 0.0)
        nt, _ = m.nll(obs, bkg, Mt, ft) if ft > 0 else (n0, 0)
        # truth excluded if its likelihood is >3.84 worse than the best over a coarse f grid at this M
        best = min([m.nll(obs, bkg, Mt, f)[0] for f in np.r_[0, np.logspace(-3, 0, 16)]] + [n0])
        excl_truth += 2 * (nt - best) > 3.84
        n1, _ = m.nll(obs, bkg, Mt, 1.0)
        excl_f1 += 2 * (n1 - best) > 3.84
    rows.append(dict(M=Mt, f_true=ft, frac_truth_excluded=excl_truth / NM, frac_f1_excluded=excl_f1 / NM))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("catalog/macho_mock_coverage.csv", index=False)

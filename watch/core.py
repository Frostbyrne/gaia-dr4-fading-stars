"""Dimming Stars Watch: shared logic implementing watch/PREREG.md exactly."""
import numpy as np, pandas as pd

STATUSES = ["dip: deepening", "dip: deep", "dip: recovering", "entering? (early warning)", "quiet", "no recent data"]
DIP = {"dip: deepening", "dip: deep", "dip: recovering"}


def nightly(mjd, mag):
    """Nightly medians as a Series indexed by integer night (floor MJD)."""
    d = pd.DataFrame(dict(n=np.floor(np.asarray(mjd, float)), m=np.asarray(mag, float))).dropna()
    return d.groupby("n").m.median()


def ztf_dr_band(df, fid):
    """IRSA ZTF DR light-curve rows for one band (catflags==0, magerr<0.2)."""
    s = df[(df.filtercode == fid) & (df.catflags == 0) & (df.magerr < 0.2)]
    return s


def baseline(nm):
    """b = 20th percentile of nightly medians; s = 1.4826*MAD of nights brighter than the median; T = max(0.3, 5s)."""
    v = nm.values
    if len(v) < 10:
        return None
    b = float(np.percentile(v, 20))
    bright = v[v <= np.median(v)]
    s = float(1.4826 * np.median(np.abs(bright - np.median(bright)))) if len(bright) >= 5 else 0.05
    return dict(b=b, s=s, T=max(0.3, 5 * s), n=len(v))


def classify(nm, base, t):
    """Pre-registered status at time t (MJD) from nightly medians nm (Series indexed by night)."""
    w1 = nm[(nm.index > t - 14) & (nm.index <= t)]
    w0 = nm[(nm.index > t - 45) & (nm.index <= t - 14)]
    if len(w1) == 0:
        return "no recent data", np.nan, np.nan
    d1 = float(np.median(w1.values)) - base["b"]
    d0 = float(np.median(w0.values)) - base["b"] if len(w0) else np.nan
    T = base["T"]
    if d1 > T:
        if np.isnan(d0):
            st = "dip: deep"
        elif d1 - d0 > 0.15:
            st = "dip: deepening"
        elif d0 - d1 > 0.15:
            st = "dip: recovering"
        else:
            st = "dip: deep"
    elif d1 > 0.15 and not np.isnan(d0) and d1 - d0 > 0.10:
        st = "entering? (early warning)"
    else:
        st = "quiet"
    return st, d1, d0


def alert_like(s, ref_mjd_max=58850.0):
    """Censor DR data to mimic the alert stream: keep a point only if it differs from the 2018 reference level by
    > 5 sigma (its own magerr), else replace it by the reference level."""
    ref_pts = s[s.mjd < ref_mjd_max]
    if len(ref_pts) < 5:
        ref_pts = s.iloc[: max(5, len(s) // 10)]
    mref = float(np.median(ref_pts.mag))
    dev = np.abs(s.mag.values - mref) > 5 * np.maximum(s.magerr.values, 0.01)
    m = np.where(dev, s.mag.values, mref)
    return s.mjd.values, m, mref


def ref_mag_from_detection(magpsf_corr, magpsf, isdiffpos):
    """Reference-image magnitude implied by a corrected ALeRCE detection."""
    fc = 10 ** (-0.4 * magpsf_corr); fd = 10 ** (-0.4 * magpsf)
    fr = fc - (1 if isdiffpos > 0 else -1) * fd
    return -2.5 * np.log10(fr) if fr > 0 else np.nan

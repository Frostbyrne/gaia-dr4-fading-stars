"""Replay validation of the pre-registered watch rules (watch/PREREG.md) on historical ZTF DR light curves.
Usage: python watch/validate.py WATCHLIST.csv OUT_PREFIX"""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from core import nightly, baseline, classify, alert_like, ztf_dr_band, DIP

W = pd.read_csv(sys.argv[1]); pref = sys.argv[2]
C = pd.read_csv("data/watch/control/control_stars.csv")

def load(path):
    try:
        d = pd.read_csv(path)
    except Exception:
        return None
    if "filtercode" not in d: return None
    for fid in ("zr", "zg"):
        s = ztf_dr_band(d, fid).sort_values("mjd")
        if len(s) >= 40: return s
    return None

def replay(s, mode):
    nm_full = nightly(s.mjd, s.mag); bf = baseline(nm_full)
    if bf is None: return []
    mj, mc, _ = alert_like(s); nm_cen = nightly(mj, mc)
    t0, t1 = nm_full.index.min() + 60, nm_full.index.max()
    out = []
    for t in np.arange(t0, t1 + 1, 7.0):
        w1 = nm_full[(nm_full.index > t - 14) & (nm_full.index <= t)]
        if len(w1) == 0: continue
        truth = bool(np.mean(w1.values > bf["b"] + bf["T"]) >= 0.5)
        if mode == "full":
            base = bf
        else:
            past = nm_full[nm_full.index <= t - 14]
            base = baseline(past)
            if base is None: continue
        st, d1, d0 = classify(nm_cen, base, t)
        out.append(dict(t=t, truth=truth, status=st, d1=d1))
    return out

res = {}
for mode in ("full", "causal"):
    rows = []
    for sid in W.source_id:
        s = load(f"data/xc/ztf/{sid}.csv")
        if s is None: continue
        for r in replay(s, mode): rows.append(dict(source_id=sid, **r))
    R = pd.DataFrame(rows)
    R["flag_dip"] = R.status.isin(DIP); R["flag_any"] = R.flag_dip | (R.status == "entering? (early warning)")
    tw = R[R.truth]
    week_recall = float(tw.flag_dip.mean()) if len(tw) else np.nan
    # events: runs of consecutive truth-dip weeks (in each star's sequence of weeks with data), length >= 2
    ev, ev_hit = 0, 0
    for sid, g in R.groupby("source_id"):
        tr = g.truth.values; fa = g.flag_any.values; i = 0
        while i < len(tr):
            if tr[i]:
                j = i
                while j + 1 < len(tr) and tr[j + 1]: j += 1
                if j - i + 1 >= 2:
                    ev += 1; ev_hit += int(fa[i:min(i + 2, j + 1)].any())
                i = j + 1
            else:
                i += 1
    quiet_fa = float(R[~R.truth].flag_any.mean())
    # control stars
    crow = []
    for sid in C.source_id:
        s = load(f"data/watch/control/{sid}.csv")
        if s is None: continue
        for r in replay(s, mode): crow.append(dict(source_id=sid, **r))
    CR = pd.DataFrame(crow)
    CR["flag_any"] = CR.status.isin(DIP) | (CR.status == "entering? (early warning)")
    ctrl_fa = float(CR.flag_any.mean()) if len(CR) else np.nan
    res[mode] = dict(watch_stars=int(R.source_id.nunique()), weeks=len(R), truth_dip_weeks=int(len(tw)),
                     week_recall_dip=week_recall, events=ev, events_flagged_within_2wk=ev_hit,
                     event_recall=ev_hit / ev if ev else np.nan, watch_quiet_week_flag_rate=quiet_fa,
                     control_stars=int(CR.source_id.nunique()) if len(CR) else 0, control_weeks=len(CR),
                     control_false_alarm_rate=ctrl_fa,
                     control_stars_ever_flagged=int(CR[CR.flag_any].source_id.nunique()) if len(CR) else 0)
    R.to_csv(f"{pref}_replay_{mode}.csv", index=False)
    if len(CR): CR.to_csv(f"{pref}_control_{mode}.csv", index=False)
res["prereg_criteria"] = dict(event_recall_min=0.80, false_alarm_max=0.02)
for m in ("full", "causal"):
    res[m]["passes"] = bool(res[m]["event_recall"] >= 0.8 and res[m]["control_false_alarm_rate"] <= 0.02)
json.dump(res, open(f"{pref}_validation.json", "w"), indent=1)
print(json.dumps(res, indent=1))

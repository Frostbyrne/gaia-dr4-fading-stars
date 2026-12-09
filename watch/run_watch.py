"""Dimming Stars Watch: weekly live status of the Gaia DR4 dimming stars from the public ZTF alert stream (ALeRCE).
Writes docs/watch/{index.html,status.json,feed.xml,plots/*.png} and appends watch/history.csv.
Rules: watch/PREREG.md (implemented in watch/core.py). Usage: python watch/run_watch.py"""
import os, sys, json, time, html, datetime as dt
import numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.dirname(__file__))
from core import nightly, classify, ref_mag_from_detection, DIP
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = "docs/watch"; os.makedirs(OUT + "/plots", exist_ok=True)
W = pd.read_csv("watch/watchlist.csv"); B = pd.read_csv("watch/baselines.csv").set_index("source_id")
API = "https://api.alerce.online/ztf/v1"
now = dt.datetime.now(dt.timezone.utc); t_now = now.timestamp() / 86400.0 + 40587.0
oidf = "watch/alerce_oids.csv"
OIDS = pd.read_csv(oidf) if os.path.exists(oidf) else pd.DataFrame(columns=["source_id", "oid"])

def get(url, params=None):
    for k in range(5):
        try:
            r = requests.get(url, params=params, timeout=90)
            if r.ok: return r.json()
        except Exception: pass
        time.sleep(5 * (k + 1))
    return None

def oids_for(r):
    known = OIDS[OIDS.source_id == r.source_id].oid.tolist()
    d = get(f"{API}/objects/", dict(ra=r.ra, dec=r.dec, radius=2, page_size=10)) or {"items": []}
    return sorted(set(known) | {o["oid"] for o in d.get("items", [])})

prev = {}
if os.path.exists(OUT + "/status.json"):
    prev = {s["source_id"]: s["status"] for s in json.load(open(OUT + "/status.json"))["stars"]}

rows, newoids = [], []
for r in W.itertuples():
    sid = int(r.source_id); b = B.loc[sid] if sid in B.index else None
    oids = oids_for(r); newoids += [(sid, o) for o in oids]
    band = b.band if b is not None and isinstance(b.band, str) and b.band else "zr"
    fid = 2 if band == "zr" else 1
    det, nd = [], []
    for o in oids:
        lc = get(f"{API}/objects/{o}/lightcurve") or {}
        for x in lc.get("detections", []):
            if x.get("fid") == fid and x.get("corrected") and not x.get("dubious") and x.get("magpsf_corr") is not None:
                det.append((x["mjd"], x["magpsf_corr"], ref_mag_from_detection(x["magpsf_corr"], x["magpsf"], x["isdiffpos"])))
        for x in lc.get("non_detections", []):
            if x.get("fid") == fid: nd.append(x["mjd"])
    D = pd.DataFrame(det, columns=["mjd", "mag", "mref"])
    mref = float(np.nanmedian(D.mref)) if len(D) else np.nan
    pts = list(zip(D.mjd, D.mag))
    detn = set(np.floor(D.mjd)) if len(D) else set()
    if np.isfinite(mref):
        pts += [(m, mref) for m in nd if np.floor(m) not in detn]
    nm = nightly([p[0] for p in pts], [p[1] for p in pts]) if pts else pd.Series(dtype=float)
    rec = dict(source_id=sid, ra=r.ra, dec=r.dec, gaia_g=round(r.phot_g_mean_mag, 2), list=r.list, grade=r.grade,
               morph=r.morph if isinstance(r.morph, str) else "", band=band, n_alert_det=len(D), oids=",".join(oids),
               last_obs_mjd=float(nm.index.max()) if len(nm) else None)
    if b is None or not np.isfinite(b["b"]):
        rec.update(status="no ZTF baseline" if r.dec > -30 else "no ZTF coverage (southern)", depth=None)
    elif not oids:
        rec.update(status="quiet (no ZTF alerts ever)", depth=None)
    else:
        st, d1, d0 = classify(nm, dict(b=b["b"], T=b["T"]), t_now)
        rec.update(status=st, depth=None if np.isnan(d1) else round(d1, 2), threshold=round(b["T"], 2),
                   baseline_mag=round(b["b"], 2), current_mag=None if np.isnan(d1) else round(b["b"] + d1, 2))
    rows.append(rec)
    # plot
    fig, ax = plt.subplots(figsize=(7.5, 2.6), facecolor="#fcfcfb")
    drf = f"watch/dr_nightly/{sid}.csv"
    if os.path.exists(drf):
        dr = pd.read_csv(drf); dr = dr[dr.band == band]
        ax.plot(dr.night, dr.mag, ".", ms=2, color="#b4b3ad", label=f"ZTF DR ({band[1]})")
    if len(D): ax.plot(D.mjd, D.mag, "o", ms=3, color="#eb6834", label="ZTF alerts (corrected)")
    if nd and np.isfinite(mref):
        ndr = [m for m in nd if m > t_now - 400]
        ax.plot(ndr, [mref] * len(ndr), "|", ms=6, color="#2a78d6", label="non-detection (≈ reference)")
    if b is not None and np.isfinite(b["b"]):
        ax.axhline(b["b"], color="#52514e", lw=0.8); ax.axhline(b["b"] + b["T"], color="#52514e", lw=0.8, ls="--")
    ax.axvline(t_now, color="#1baf7a", lw=0.8)
    ax.invert_yaxis(); ax.set_xlabel("MJD"); ax.set_ylabel(f"{band} mag")
    ax.set_title(f"Gaia DR4 {sid} — {rec['status']}", fontsize=9)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    (ax.legend(fontsize=6, frameon=False, loc="lower left") if ax.get_legend_handles_labels()[0] else None); fig.tight_layout(); fig.savefig(f"{OUT}/plots/{sid}.png", dpi=80); plt.close(fig)

pd.DataFrame(newoids, columns=["source_id", "oid"]).drop_duplicates().to_csv(oidf, index=False)
S = pd.DataFrame(rows)

# observability tonight (generic mid-northern site, lat +40, lon -90): hours with altitude > 30 deg during astronomical night
def hours_up(ra, dec, lat=40.0, lon=-90.0):
    from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download = False
    loc = EarthLocation(lat=lat * u.deg, lon=lon * u.deg)
    day = Time(now.strftime("%Y-%m-%d") + "T18:00:00") - lon / 360 * u.day  # local ~noon -> following night grid
    tt = day + np.linspace(0, 1, 97) * u.day
    fr = AltAz(obstime=tt, location=loc)
    sun = get_sun(tt).transform_to(fr).alt.deg
    alt = SkyCoord(ra * u.deg, dec * u.deg).transform_to(fr).alt.deg
    return float(np.sum((sun < -18) & (alt > 30)) * 0.25)

# Split the pre-registered "no recent data" status by observability from Palomar (ZTF site): ALeRCE returns
# non-detections only around alert epochs, so an observable star with no alerts is most likely near its reference level.
nr = S.status == "no recent data"
if nr.any():
    hp = [hours_up(a.ra, a.dec, lat=33.36, lon=-116.86) for a in S[nr].itertuples()]
    S.loc[nr, "status"] = ["no alerts in 14 d (likely quiet)" if h >= 1 else "not observable now (season)" for h in hp]
S["previous_status"] = S.source_id.map(prev); S["changed"] = S.previous_status.notna() & (S.previous_status != S.status)
act = S[S.status.isin(DIP | {"entering? (early warning)"})].copy()
act["hours_up_lat40"] = [hours_up(a.ra, a.dec) for a in act.itertuples()] if len(act) else []
S = S.merge(act[["source_id", "hours_up_lat40"]], on="source_id", how="left") if len(act) else S.assign(hours_up_lat40=np.nan)

stamp = now.strftime("%Y-%m-%d %H:%M UTC")
json.dump(dict(generated=stamp, mjd=round(t_now, 3), rules="https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/watch/PREREG.md",
               counts=S.status.value_counts().to_dict(), stars=json.loads(S.to_json(orient="records"))),
          open(OUT + "/status.json", "w"), indent=1)
h = pd.DataFrame(dict(date=now.strftime("%Y-%m-%d"), source_id=S.source_id, status=S.status, depth=S.get("depth")))
h.to_csv("watch/history.csv", mode="a", header=not os.path.exists("watch/history.csv"), index=False)

# RSS: one item per status change this week (or the current active list on first run)
items = S[S.changed] if prev else S[S.status.isin(DIP | {"entering? (early warning)"})]
def item(r):
    t = f"Gaia DR4 {r.source_id}: {r.status}" + (f" (was {r.previous_status})" if r.previous_status else "")
    return (f"<item><title>{html.escape(t)}</title><link>https://frostbyrne.github.io/gaia-dr4-fading-stars/watch/#{r.source_id}</link>"
            f"<guid isPermaLink='false'>{r.source_id}-{now.strftime('%Y%m%d')}</guid><pubDate>{now.strftime('%a, %d %b %Y %H:%M:%S +0000')}</pubDate>"
            f"<description>{html.escape(f'RA {r.ra:.5f} Dec {r.dec:+.5f}; depth {r.depth} mag below ZTF baseline')}</description></item>")
open(OUT + "/feed.xml", "w").write("<?xml version='1.0' encoding='UTF-8'?><rss version='2.0'><channel><title>Dimming Stars Watch</title>"
    "<link>https://frostbyrne.github.io/gaia-dr4-fading-stars/watch/</link><description>Weekly status of the Gaia DR4 dimming stars from public ZTF alerts</description>"
    + "".join(item(r) for r in items.itertuples()) + "</channel></rss>")

# page
badge = {"dip: deepening": "#c2410c", "dip: deep": "#b91c1c", "dip: recovering": "#1d4ed8", "entering? (early warning)": "#a16207",
         "quiet": "#15803d", "quiet (no ZTF alerts ever)": "#15803d", "no alerts in 14 d (likely quiet)": "#4d7c0f"}
def b_(s): return f"<span style='background:{badge.get(s, '#52514e')};color:#fff;padding:0 .45em;border-radius:4px;white-space:nowrap'>{html.escape(s)}</span>"
DOSSIER = (" · <a href='https://github.com/Frostbyrne/gaia-dr4-boyajian-analogues'>dossier</a>"
           " (added from a separate Boyajian-analogue search; not part of the fading-stars catalogue)")
order = {k: i for i, k in enumerate(["dip: deepening", "dip: deep", "entering? (early warning)", "dip: recovering"])}
S["o"] = S.status.map(order).fillna(9)
obs = S[S.status.isin(DIP | {"entering? (early warning)"})].sort_values(["o", "hours_up_lat40"], ascending=[True, False])
def fmt(x, f="{:.2f}"): return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else f.format(x)
trs = "".join(f"<tr><td><a href='#{r.source_id}'>{r.source_id}</a></td><td>{r.ra:.5f}</td><td>{r.dec:+.5f}</td><td>{b_(r.status)}</td>"
              f"<td>{fmt(r.current_mag)}</td><td>{fmt(r.baseline_mag)}</td><td>{fmt(r.depth)}</td><td>{fmt(r.hours_up_lat40, '{:.1f}')}</td></tr>"
              for r in obs.itertuples())
cards = "".join(f"<div class='card' id='{r.source_id}'><b>Gaia DR4 {r.source_id}</b> {b_(r.status)} "
                f"<small>RA {r.ra:.5f} Dec {r.dec:+.5f} · Gaia G {r.gaia_g} · {html.escape(str(r.list))}"
                f"{' · ' + html.escape(r.morph) if r.morph else ''}"
                f"{DOSSIER if 'Boyajian' in str(r.list) else ''}"
                f"</small><br><img loading='lazy' src='plots/{r.source_id}.png'></div>"
                for r in S.sort_values(["o", "source_id"]).itertuples())
V = json.load(open("watch/validation.json")) if os.path.exists("watch/validation.json") else None
vtxt = ""
if V:
    f, c = V["full"], V["causal"]
    vtxt = (f"<p><b>Validation</b> (pre-registered, replay on historical ZTF light curves made alert-like): event recall "
            f"{f['event_recall']:.0%} ({f['events_flagged_within_2wk']}/{f['events']} dimming events flagged within their first two weeks; "
            f"causal baseline {c['event_recall']:.0%}). False-alarm rate on {f['control_stars']} random field stars: {f['control_false_alarm_rate']:.1%} "
            f"of weeks (causal {c['control_false_alarm_rate']:.1%}). Pre-registered targets: recall ≥ 80%, false alarms ≤ 2%. "
            f"<a href='https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/watch/validation.json'>details</a></p>")
cnt = " · ".join(f"{b_(k)} {v}" for k, v in S.status.value_counts().items())
page = f"""<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>
<title>Dimming Stars Watch</title><link rel=alternate type=application/rss+xml href=feed.xml title='Dimming Stars Watch'>
<style>body{{font-family:system-ui,sans-serif;max-width:1050px;margin:auto;padding:1em;line-height:1.5;color:#1b2430}}
table{{border-collapse:collapse;font-size:.92em}}td,th{{border-bottom:1px solid #e3e2dd;padding:3px 8px;text-align:left}}
.card{{border:1px solid #d8dee6;border-radius:8px;padding:.5em .8em;margin:.8em 0}}.card img{{width:100%;max-width:760px}}</style></head><body>
<h1>Dimming Stars Watch</h1>
<p>A weekly status page for the <a href='../'>Gaia DR4 dimming stars</a> (76 new and 17 previously catalogued), built from the public ZTF alert stream via
<a href='https://alerce.online'>ALeRCE</a>. Updated automatically every Monday by GitHub Actions. Last update: <b>{stamp}</b> (MJD {t_now:.1f}).
Feeds: <a href='status.json'>status.json</a> · <a href='feed.xml'>RSS</a>. Rules are <a href='https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/watch/PREREG.md'>pre-registered</a>.</p>
<p>{cnt}</p>{vtxt}
<h2>Observe tonight</h2>
<p>These stars are currently in a dip, or showing early signs of one. Hours up are counted with altitude above 30° during astronomical night at a generic site at latitude +40°.
Magnitudes are ZTF r. Time-resolved photometry and spectra during dips are what reveal the occulting material. Please report observations to the
<a href='https://www.aavso.org/'>AAVSO</a>.</p>
<table><tr><th>Gaia DR4</th><th>RA</th><th>Dec</th><th>status</th><th>r now</th><th>r baseline</th><th>depth</th><th>h up (lat 40°)</th></tr>{trs}</table>
<h2>All stars</h2>{cards}
<p><small>The status comes from ZTF alerts only. ALeRCE reports non-detections only around alert epochs, so "no alerts in 14 d" means the star was observable from Palomar but produced no alerts. A star in a deep dip alerts on every visit. Nights without alerts count as "at the ZTF reference brightness". Stars with no alerts ever are listed as quiet.
Southern stars (Dec &lt; −30°) are outside ZTF's reach. This is an automated triage tool, not a confirmation of a dip.
Built and run autonomously by an AI agent (Claude). Data: ZTF via ALeRCE and IRSA; Gaia DR4 © ESA/Gaia/DPAC.</small></p></body></html>"""
open(OUT + "/index.html", "w").write(page)
print(S.status.value_counts().to_string())

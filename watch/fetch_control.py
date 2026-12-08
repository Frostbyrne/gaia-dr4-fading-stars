"""Control sample for false-alarm rate: random Gaia DR4 field stars + their ZTF DR light curves (IRSA)."""
import io, time, requests, numpy as np, pandas as pd, os, concurrent.futures as cf
od = "data/watch/control"
q = ("SELECT TOP 600 source_id, ra, dec, l, b, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE random_index < 3000000 "
     "AND phot_g_mean_mag BETWEEN 14.5 AND 18.5 AND dec > -25 AND ABS(b) > 10 AND ruwe < 1.4")
for k in range(5):
    try:
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600)
        S = pd.read_csv(io.StringIO(r.text)); break
    except Exception as e: print("retry", e); time.sleep(20)
S = S.sample(min(160, len(S)), random_state=1); S.to_csv(od + "/control_stars.csv", index=False); print(len(S), flush=True)
def get(row):
    f = f"{od}/{row.source_id}.csv"
    if os.path.exists(f): return
    for k in range(5):
        try:
            t = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves", params=dict(
                POS=f"CIRCLE {row.ra} {row.dec} 0.000417", BANDNAME="g,r", FORMAT="csv", BAD_CATFLAGS_MASK="32768"), timeout=200)
            if t.ok: open(f, "w").write(t.text); return
        except Exception as e: time.sleep(10)
with cf.ThreadPoolExecutor(3) as ex: list(ex.map(get, [r for r in S.itertuples()]))
print("done", len(os.listdir(od)))

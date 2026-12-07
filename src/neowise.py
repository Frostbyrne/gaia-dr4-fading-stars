"""NEOWISE-R single-exposure W1/W2 light curves (IRSA neowiser_p1bs_psd) for gold objects; 6-month visit medians."""
import sys, io, time, requests, numpy as np, pandas as pd, concurrent.futures as cf, os
G = pd.read_csv(sys.argv[1]); od = sys.argv[2]; os.makedirs(od, exist_ok=True)
def q(r):
    f = f"{od}/{int(r.source_id)}.csv"
    if os.path.exists(f): return
    adql = (f"SELECT mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags,moon_masked,saa_sep FROM neowiser_p1bs_psd "
            f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{2.5/3600}))=1")
    for k in range(5):
        try:
            t = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql), timeout=300)
            if t.ok: open(f, "w").write(t.text); return
        except Exception as e: print("retry", e)
        time.sleep(10)
with cf.ThreadPoolExecutor(3) as ex: list(ex.map(q, [r for r in G.itertuples()]))
rows = []
for r in G.itertuples():
    d = pd.read_csv(f"{od}/{int(r.source_id)}.csv")
    d = d[(d.qual_frame > 0) & (d.cc_flags.astype(str).str.zfill(4).str[:2] == "00") & d.w1mpro.notna()]
    if len(d) < 5: continue
    d["visit"] = np.round(d.mjd / 182.6).astype(int)
    v = d.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median"), n=("mjd", "size")).reset_index()
    v.to_csv(f"{od}/{int(r.source_id)}_visits.csv", index=False)
    rows.append(dict(source_id=r.source_id, n_visits=len(v), w1_range=float(v.w1.max() - v.w1.min()),
                     w1_bright=float(v.w1.min()), w1_faint=float(v.w1.max()), w12_range=float((v.w1 - v.w2).max() - (v.w1 - v.w2).min())))
pd.DataFrame(rows).to_csv(f"{od}/summary.csv", index=False); print(pd.DataFrame(rows).sort_values("w1_range", ascending=False).head(25).to_string())

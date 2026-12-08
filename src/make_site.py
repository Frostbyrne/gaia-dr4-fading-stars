"""Build catalog/ CSVs and the GitHub Pages site (docs/) from classified candidates + visual vetting.
Usage: python make_site.py classified.csv vetting.csv inject.csv XCDIR
"""
import sys, os, shutil, html, json
import numpy as np, pandas as pd

C = pd.read_csv(sys.argv[1]); V = pd.read_csv(sys.argv[2]); I = pd.concat([pd.read_csv(f) for f in sys.argv[3].split(",")]); XD = sys.argv[4]
C = C.merge(V, on="source_id", how="left")
C["plx_snr"] = C.parallax / C.parallax_error
C["M_G"] = np.where(C.plx_snr > 5, C.phot_g_mean_mag + 5 * np.log10(C.parallax.clip(lower=1e-3) / 100), np.nan)
C["w2w3"] = np.where(C.get("aw_w3snr", pd.Series(0, index=C.index)) > 5, C.aw_w2mpro - C.aw_w3mpro, np.nan)
os.makedirs("catalog", exist_ok=True); os.makedirs("docs/plots", exist_ok=True)
T = lambda t: t * 1.0 + 2455197.5 - 2400000.5  # Gaia time -> MJD
keep = ["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "ruwe",
        "pathway", "base_g", "quiet_rms", "ev_start", "ev_end", "ev_depth", "ev_dbp", "ev_drp", "chroma", "ev_nvisits",
        "ev_max_lo", "ev_max_hi", "n_events", "f_dim", "ir_excess", "aw_w1mpro", "aw_w2mpro", "simbad_id", "simbad_otype",
        "vsx_name", "vsx_type", "ztf_cov", "ztf_confirm", "ztf_maxdip", "ztf_run_nights_zg", "ztf_run_nights_zr",
        "ztf_last_mjd", "M_G", "plx_snr", "w2w3", "flag_epsl", "flag_cotemporal", "flag_blend", "flag_crowded", "known", "tier", "grade", "morph", "note"]
keep = [k for k in keep if k in C.columns]
C["ev_start_mjd"] = T(C.ev_start); C["ev_end_mjd"] = T(C.ev_end)
keep[keep.index("ev_end") + 1:keep.index("ev_end") + 1] = ["ev_start_mjd", "ev_end_mjd"]
C[keep].sort_values(["tier", "grade", "ev_depth"], ascending=[True, True, False]).to_csv("catalog/all_candidates.csv", index=False)
G = C[C.grade.isin(["A", "B"]) & C.tier.str.startswith(("1", "2", "3"))].sort_values(["grade", "tier", "ev_depth"], ascending=[True, True, False])
G[keep].to_csv("catalog/gold_new_dimming_events.csv", index=False)
for s in G.source_id:
    src = f"{XD}/plots/{s}.png"
    if os.path.exists(src): shutil.copy(src, f"docs/plots/{s}.png")

# --- absolute magnitude + CMD figure
G = C[C.grade.isin(["A", "B"]) & C.tier.str.startswith(("1", "2", "3"))].sort_values(["grade", "tier", "ev_depth"], ascending=[True, True, False])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
AT = pd.read_csv("data/attrs_AB.csv"); AT = AT[AT.parallax / AT.parallax_error > 5]
fig, ax = plt.subplots(figsize=(6.4, 6.0), facecolor="#fcfcfb"); ax.set_facecolor("#fcfcfb")
ax.scatter(AT.bp_rp, AT.phot_g_mean_mag + 5 * np.log10(AT.parallax / 100), s=3, c="#c9c8c2", lw=0, label="searched candidates (ϖ/σ>5)")
for gr, col, mk in (("A", "#2a78d6", "o"), ("B", "#eb6834", "^")):
    q = G[(G.grade == gr) & G.M_G.notna()]
    ax.scatter(q.bp_rp, q.M_G, s=46, c=col, marker=mk, edgecolors="#fcfcfb", linewidths=1.2, label=f"grade {gr} new dimming stars", zorder=3)
for sid, lab in ((2241990009599974656, "M dwarf, 144 pc, ~8-yr event"), (420785642573832576, "M dwarf, >4-mag event"),
                 (728670102601913728, "Sun-like, 0.7 kpc above plane, warm dust")):
    q = G[G.source_id == sid]
    if len(q) and np.isfinite(q.M_G.iloc[0]):
        ax.annotate(lab, (q.bp_rp.iloc[0], q.M_G.iloc[0]), xytext=(9, 7), textcoords="offset points", fontsize=8, color="#0b0b0b")
ax.invert_yaxis(); ax.set_xlabel("BP − RP (mag, mean over DR4, includes dimming)", color="#52514e"); ax.set_ylabel("absolute G (mag)", color="#52514e")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.tick_params(colors="#52514e"); ax.grid(color="#ebeae6", lw=0.6); ax.set_axisbelow(True)
ax.legend(fontsize=8, frameon=False, loc="lower left"); ax.set_title("Where the new dimming stars sit (no extinction correction)", fontsize=10, color="#0b0b0b")
fig.tight_layout(); fig.savefig("docs/cmd.png", dpi=110); plt.close(fig)
R2 = I[(I.n_in >= 3) & (I.depth > 0)]
grid = R2.pivot_table(index="depth", columns="dur", values="recovered", aggfunc="mean")
grid.to_csv("catalog/injection_recovery.csv")
fp = I[I.depth == 0].drop_duplicates("source_id").recovered.mean()
json.dump(dict(n_all=int(len(C)), n_gold=int(len(G)), nA=int((G.grade == "A").sum()), nB=int((G.grade == "B").sum()),
               fp=float(fp)), open("catalog/summary.json", "w"), indent=1)

def row(r):
    name = f"Gaia DR4 {r.source_id}"
    ids = " / ".join(x for x in [str(r.simbad_id) if pd.notna(r.simbad_id) else "", str(r.vsx_name) if pd.notna(r.vsx_name) else ""] if x)
    return (f"<div class='card'><h3>{name} <span class='g{r.grade}'>{r.grade}</span></h3>"
            f"<p>RA {r.ra:.5f} Dec {r.dec:+.5f} &middot; G={r.phot_g_mean_mag:.2f} &middot; BP&minus;RP={r.bp_rp:.2f}"
            f" &middot; depth {r.ev_depth:.2f} mag &middot; resolved &ge;{r.ev_max_lo:.0f} d ({int(r.ev_nvisits)} visits)"
            f" &middot; {'ZTF-confirmed' if r.ztf_confirm else ('no ZTF coverage' if not r.ztf_cov else 'ZTF: no sustained dip')}"
            f"{' &middot; IR excess' if r.ir_excess else ''}{' &middot; ' + html.escape(ids) if ids else ''}</p>"
            f"<p class='note'>{html.escape(str(r.morph)) if pd.notna(r.morph) else ''}: {html.escape(str(r.note)) if pd.notna(r.note) else ''}</p>"
            f"<img loading='lazy' src='plots/{r.source_id}.png'></div>")

gtab = grid.round(2).to_html(classes="grid", na_rep="–")
page = f"""<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>
<title>Gaia DR4 Fading Stars</title><style>
body{{font-family:system-ui,sans-serif;max-width:1100px;margin:auto;padding:1em;line-height:1.5;color:#1b2430}}
.card{{border:1px solid #d8dee6;border-radius:8px;padding:.6em 1em;margin:1em 0}} .card img{{width:100%}}
.gA{{background:#1a7f37;color:#fff;padding:0 .4em;border-radius:4px}} .gB{{background:#bf8700;color:#fff;padding:0 .4em;border-radius:4px}}
.note{{color:#444;font-size:.92em}} table.grid{{border-collapse:collapse}} table.grid td,table.grid th{{border:1px solid #ccc;padding:2px 8px;text-align:center}}
code{{background:#f2f4f7;padding:0 .3em}}</style></head><body>
<h1>Gaia DR4 Fading Stars</h1>
<p><b>To our knowledge (prior-art check, 6 Dec 2026), the first all-sky, full-depth (G&nbsp;&lt;&nbsp;19) search of Gaia DR4 epoch photometry for long-duration stellar dimming events.</b>
From 403 million Gaia DR4 variability summaries we extracted 18,413 light curves, detected multi-visit dimming
events with simultaneous G, BP and RP fading, removed scan, crowding and blend systematics, cross-matched SIMBAD, VSX, the ASAS-SN variable catalogue, Gaia Science Alerts and AllWISE, and
checked every candidate against independent ZTF photometry. <b>{len(G)} vetted new dimming stars</b>
({(G.grade=='A').sum()} grade A, {(G.grade=='B').sum()} grade B) have no prior variability classification in SIMBAD, VSX or the ASAS-SN variable catalogue, and no Gaia Science Alert. A further {int((C.known & C.grade.isin(['A','B'])).sum())} vetted dimmers turned out to be already catalogued; they are listed with flags in the full table.</p>
<p>Downloads: <a href='https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/gold_new_dimming_events.csv'>gold catalogue (CSV)</a> &middot;
<a href='https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/all_candidates.csv'>all {len(C)} candidates with flags</a> &middot;
<a href="https://github.com/Frostbyrne/gaia-dr4-fading-stars">code and reproduction</a> · <b><a href="halo-wide-binaries.html">New: Gaia DR4 halo wide binaries</a></b> · <b><a href="watch/">Dimming Stars Watch: live weekly status</a></b></p>
<h2>Highlights (all new: no SIMBAD class, VSX/ASAS-SN entry, or Gaia alert)</h2><ul>
<li><b>Gaia DR4 728670102601913728</b>: a Sun-like dwarf (M<sub>G</sub> ≈ 5.5, ϖ = 1.23 ± 0.02 mas) about 0.7 kpc above the Galactic plane, with a strong WISE mid-IR excess (W2−W3 ≈ 2.1, S/N 8.7) and recurrent deep occultations: up to 2.5 mag in Gaia (2017–2018) and 3.5 mag in ZTF (2019). Warm dust plus deep dimming far from any star-forming region is reminiscent of the planetary-collision debris system ASASSN-21qj.</li>
<li><b>Gaia DR4 2241990009599974656</b>: an M dwarf at only 144 pc (ϖ = 6.95 ± 0.03 mas) with a mid-IR excess (W2−W3 ≈ 1.1). It faded from 2017, was ~2.5 mag faint through 2020–2023, and is recovering in 2024–25: a decade-scale occultation of a nearby, dusty M dwarf.</li>
<li><b>Gaia DR4 420785642573832576</b>: an M dwarf at ~420 pc that was quiescent for five years, then dropped by more than 4 mag in Gaia G in late 2019 (2.5 mag in ZTF r, ~100 d). Its low luminosity rules out an R CrB star.</li>
<li><b>Gaia DR4 6847340813826419200</b>: flat for five years, then a plunge of more than 3 mag at the end of DR4 (late 2019), still ~1.5–2 mag faint in sparse 2022 ZTF data.</li>
<li><b>Southern-sky events that only Gaia saw:</b> 5862234328699021056 (1.2 mag for ~1.5 yr, sharp ingress and slow egress) and 5878712713779448448 (~1 mag for 100–150 d).</li>
<li><b>Multi-year events with full recovery:</b> 4376494678749797760 (~5 yr, 0.5 mag), 5692766567155688192 (~3 yr, V-shaped, deeper in BP), 4193424820194687104 (2.5 mag deep, ~5 yr, stepwise recovery) and 4203056271558977408 (smooth 0.7-mag, ~3-yr dip in ZTF).</li>
<li><b>Nearby M dwarf with deep dips:</b> 2536139400439072384 (91 pc, high proper motion, b = −63°) shows repeated 2–3 mag ZTF dips. An eclipsing-binary origin is not yet excluded.</li></ul>
<p><img src="cmd.png" style="max-width:560px;width:100%" alt="Colour-absolute magnitude diagram of the searched candidates (grey), with grade A (blue circles) and grade B (orange triangles) new dimming stars"></p>
<h2>Physical characterisation: what is blocking the light?</h2>
<p><b>The dimming is mostly grey.</b> Gaia measures G, BP and RP in the same transit, so the ratio of BP to RP dimming during an event (A<sub>BP</sub>/A<sub>RP</sub>) is a direct, calibration-robust extinction-law measurement. Diffuse interstellar dust gives ≈1.55–1.75 in Gaia's bands (Casagrande &amp; VandenBerg 2018: 1.66 for solar-type stars). Across the 76 new events the median is <b>1.21</b>. 51 of 76 are grey (&lt;1.3), meaning the occulters are dominated by grains larger than ~1 µm or by optically thick clumps that partly cover the star. Only 13 are ISM-like. Of the 34 events measured to better than ±0.15, the ISM-like ones are mostly stars <i>without</i> an infrared excess, while disk-bearing (IR-excess) stars span grey to intermediate. Table: <a href="https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/extinction_law.csv">extinction_law.csv</a>.</p>
<p><b>Mid-infrared dimming during an occultation (Gaia DR4 728670102601913728).</b> Gaia caught a 1.39-mag dip at MJD 57704.6. Six days later, NEOWISE observed the star for four days, catching the egress: W1 (3.4 µm) started ~1.25 mag below baseline (single exposures to 1.65 mag) and recovered to 0.45 mag, while W2 (4.6 µm) dipped by ~0.7 mag. NEOWISE also caught an infrared dip of ~0.7 mag at MJD 57512, inside a Gaia gap. A<sub>W1</sub>/A<sub>G</sub> ≈ 0.9 is more than 10× the interstellar value (~0.08). The occulter is nearly opaque from 0.6 to 3.4 µm, which requires optically thick clumps or grains ≫10 µm. The shallower W2 dip fits thermal emission from the same warm dust (W2−W3 ≈ 2.1) filling in at 4.6 µm. Caveat: the Gaia and NEOWISE epochs are 6 days apart.</p>
<p><img src="ir_728670102601913728.png" style="max-width:720px;width:100%" alt="Optical (Gaia, ZTF) and NEOWISE W1/W2 light curves of Gaia DR4 728670102601913728"></p>
<p><b>A decade-long occultation of a nearby M dwarf (Gaia DR4 2241990009599974656, 144 pc).</b> Pairing 13 NEOWISE visits with contemporaneous ZTF r gives A<sub>W1</sub>/A<sub>r</sub> = 0.14 ± 0.03 and A<sub>W2</sub>/A<sub>r</sub> = 0.08 ± 0.02, about twice the interstellar W1 ratio (~0.07). The infrared fades smoothly along with the optical, with no infrared brightening. This points to an extended screen of grains somewhat larger than interstellar, slowly crossing the line of sight over ~8 years.</p>
<p><img src="ir_2241990009599974656.png" style="max-width:720px;width:100%" alt="Optical and NEOWISE light curves of Gaia DR4 2241990009599974656"></p>
<p><b>Infrared response across the sample.</b> We paired every NEOWISE visit (2014–2024) with contemporaneous ZTF r or Gaia G for all 76 new stars and fitted the mid-IR dimming against the optical (<a href="https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/ir_extinction_best.csv">ir_extinction_best.csv</a>). 50 stars have enough paired visits, and 12 are constrained at ≥3σ in W1. For 7 of these 12 the infrared co-dims with A<sub>W1</sub>/A<sub>r</sub> = 0.3–0.75, which is 4–10× the interstellar value (~0.07): the extinction stays nearly grey out to 3.4 µm. Examples are 4376494678749797760 (0.42 ± 0.03), 3127346046786473984 (0.47 ± 0.06) and 275235767923804672 (0.70 ± 0.12). Two stars (3375210671016297472 and 509431675931638144) <i>brighten</i> in the mid-IR while fading in the optical, the signature of the occulting dust re-emitting the absorbed light, as seen in ASASSN-21qj. In two more, the IR varies more strongly than the optical, which points to intrinsic changes in dust emission.</p>
<h2>Validation</h2>
<ul><li><b>Known-event recovery:</b> Gaia17bpp, the 4.5-mag, multi-month occultation of a giant star, is recovered (pathway B), as a single event 4.4 mag deep.</li>
<li><b>Injection-recovery</b> into {R2.source_id.nunique()} real, ordinary DR4 light curves (dust-like chromatic trapezoids). The table gives the recovered fraction by G depth (rows, mag) and duration (columns, days) for events sampled by at least 3 Gaia epochs at full depth.
{gtab}
The control false-positive rate (no injection) is {fp:.4f} per star.</li>
<li><b>Independent blind re-vetting:</b> a second vetter (a separate AI agent) graded a shuffled sample of 48 objects (16 per grade) without seeing the first grades. All 16 grade-A objects were rated A or B (15 A), and there was no A↔C confusion. Exact agreement is 75%, Cohen's κ = 0.63 (linear-weighted 0.72). Table: <a href="https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/blind_vetting_comparison.csv">blind_vetting_comparison.csv</a>.</li>
<li><b>Systematics:</b> we found and removed a strong excess of synchronous "events" in the commissioning/EPSL weeks (t&nbsp;&lt;&nbsp;1730 d),
synchronous same-start, same-end events among neighbouring stars, and crowded bulge and Magellanic Cloud fields. We also require RUWE&nbsp;&le;&nbsp;1.4 and ipd_frac_multi_peak&nbsp;&le;&nbsp;10.</li>
<li><b>Independent confirmation:</b> a candidate is "ZTF-confirmed" when ZTF nightly medians are fainter than baseline by max(0.3 mag, 5&sigma;) on &ge;3
consecutive observed nights spanning &ge;5 days. Eclipses lasting hours cannot do this.</li></ul>
<h2>Side study: do Gaia DR4's long-period eclipsing-binary solutions hold up?</h2>
<p>To look for ε Aur-like disk eclipsers, we took the 276 DR4 <code>vari_eclipsing_binary</code> solutions with P &gt; 200 d, long primary eclipses (0.03–0.35 in phase), depths &gt; 0.2 mag and weak secondaries. We folded independent, mostly later ZTF photometry (2018–2025) on each Gaia ephemeris, an out-of-sample prediction test. ZTF sampled at least one predicted eclipse for 94 of them, and <b>only 6 (6%) show the predicted eclipse</b>. Three of the six are known detached binaries, one of whose Gaia period (205.6 d, 4181355588440691200) contradicts the 0.683-d period in VSX. The other three are very red giants whose smooth, broad variation fits long-secondary-period or ellipsoidal variability rather than eclipses. We found no new ε Aur analogue. DR4's long-period "eclipse" solutions with long eclipses should be treated with caution until independently checked. Table: <a href="https://github.com/Frostbyrne/gaia-dr4-fading-stars/blob/master/catalog/dr4_longperiod_eb_ephemeris_test.csv">dr4_longperiod_eb_ephemeris_test.csv</a>.</p>
<p><img src="eb_ephemeris_test.png" style="max-width:820px;width:100%" alt="ZTF light curves folded on Gaia DR4 eclipsing-binary ephemerides"></p>
<h2>Limitations</h2><ul><li>These are photometric candidates. Spectroscopy is needed to establish the occulter (disk, dust cloud, companion) and the host's evolutionary state.</li>
<li>Stars with infrared excess (W1&minus;W2&nbsp;&gt;&nbsp;0.3) are probably young-star/disk "dippers". They are flagged, not removed.</li>
<li>Gaia sampling is sparse (tens of visits in 5.5 yr), so durations are lower limits (resolved span), with upper limits set by the neighbouring bright epochs.</li>
<li>Visual grades were assigned by an AI agent and checked by a blind second AI vetter (κ = 0.63). No human astronomer has reviewed them yet.</li></ul>
<h2>Gallery: vetted new dimming stars</h2>
{''.join(row(r) for r in G.itertuples())}
<p>Data: ESA Gaia DR4 (CC BY-SA 3.0 IGO); ZTF via IRSA; SIMBAD (Harvard mirror); AAVSO VSX; AllWISE via IRSA.
Pipeline and catalogue built autonomously by an AI agent (Claude) in Dec 2026; every number on this page is reproducible from the repository.</p>
</body></html>"""
open("docs/index.html", "w").write(page)
print("gold", len(G), "A", (G.grade == "A").sum(), "B", (G.grade == "B").sum())

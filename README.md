# Gaia DR4 Fading Stars

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24943346.svg)](https://doi.org/10.5281/zenodo.24943346)


**This is an all-sky, full-depth (G < 19) search of Gaia DR4 epoch photometry for long-duration stellar dimming events, the occultations and "dipper" episodes that hide a star behind dust or a disk for weeks to years. Every candidate was then checked against independent ZTF photometry.**

> **Result (v1.0, 7 Dec 2026):** we found **76 new long-duration dimming stars** (41 grade A, 35 grade B; visually vetted). None of them has a prior variability classification in SIMBAD, VSX or the ASAS-SN catalogue, and none has a Gaia Science Alert. Most are confirmed by independent ZTF photometry. The candidates came from 18,413 Gaia DR4 light curves pre-selected out of 403 million variability summaries.
> Highlights:
> * **Gaia DR4 728670102601913728**, a Sun-like dwarf ~0.7 kpc above the Galactic plane with warm dust (W2−W3 ≈ 2.1) and recurrent occultations up to ~2.4 mag in Gaia G (~3.2 mag in ZTF r).
> * **2241990009599974656**, a dusty M dwarf at only 144 pc that has been dimmed by ~2.5 mag for most of a decade.
> * **420785642573832576**, an M dwarf that faded by ~3 mag in 2019.
> * **5862234328699021056** and **5878712713779448448**, southern-sky occultations that only Gaia saw.
>
> **Physics:**
> * The dimming is predominantly **grey**: the median A_BP/A_RP from simultaneous Gaia transits is 1.21, against ~1.66 for interstellar dust, and 51 of 76 events are below 1.3. This points to large grains or optically thick clumps.
> * For 728670102601913728, NEOWISE caught a dip egress 6 days after a 1.39-mag Gaia dip, with A_W1/A_G ≈ 0.9, more than 10× interstellar. The occulter is near-opaque out to 3.4 µm.
> * The 144-pc M dwarf has A_W1/A_r ≈ 0.14 (2× ISM), but treat this as approximate: a source 0.9 mag brighter lies 7.7″ away, inside the NEOWISE beam (see Corrections).
> * Across the sample, 12 stars have a ≥3σ infrared response. 7 dim nearly grey into the mid-IR (A_W1/A_r = 0.3–0.75, 4–10× ISM), and 2 *brighten* in the mid-IR while fading in the optical (dust re-emission). See `catalog/extinction_law.csv` and `catalog/ir_extinction_best.csv`.
>
> Validation: Gaia17bpp is recovered. Injection-recovery into 2,500 real light curves in two sky fields gives a false-positive rate of 0/2,500 and 72–88% recovery of 1–2 mag, ~300-day events (18–28% for 0.3–0.5 mag events). Scan, crowding and blend systematics were identified and removed.

Website and gallery: **https://frostbyrne.github.io/gaia-dr4-fading-stars/**

## Why this matters
Long, deep, non-periodic dimming of ordinary stars is rare and physically rich. The known examples are few: ε Aurigae, Gaia17bpp, ASASSN-21qj, ASASSN-24fw, EPIC 2202 and others. Their occulters are circumstellar or circumplanetary disks, debris from planetary collisions, or dust clouds. Gaia DR4 (released 2 Dec 2026) gives roughly 2 billion stars 5.5-year light curves (2014.6–2020.0), including the pre-ZTF years and the southern sky that ZTF cannot see. As far as we know (prior-art check, 2026-12-06), this is the first systematic DR4 search for such events below G = 15. Earlier DR4 efforts covered only bright FGK stars or white dwarfs.

## Pipeline (all public data, reproducible)
| Stage | What | Where |
|---|---|---|
| 1A | Stream all 1,788 `vari_summary` bulk files (403,061,676 sources). Keep dimming-skewed sources: G-mag skew > 0.8, range > 0.25, ≥ 20 epochs | `src/select_vari.py`, GH Actions `stage1.yml` |
| 1B | A long-event pathway: range > 0.8, Abbe < 0.2, BP and RP correlated with G, skew > −0.5, including Gaia's LPV class. Miras are rejected by colour/kurtosis. This was added after **Gaia17bpp** turned out to be missed by 1A | `stage1b.yml` |
| 1b | Refinement: BP/RP correlation, Abbe, and excluding Gaia's YSO/AGN/Cepheid/RR Lyr/EB/microlensing classes. This leaves 12,269 (A) + 6,144 (B) sources | `src/refine.py` |
| 2 | Extract their epoch photometry by **HTTP range reads of only the needed row groups/columns** of the 7 TB bulk `EpochPhotometry` parquet. The archive DataLink was overloaded at the time | `src/extract_lc.py`, `src/index_epoch.py` |
| 3 | Event detection. The baseline is the brightest 35% of epochs. A dimmed epoch is ΔG > max(0.2, 5σ). An event is a run of consecutive dimmed epochs spanning ≥ 3 distinct Gaia visits, with BP **and** RP dimmed > 0.1 mag in the same transits, a quiet baseline (rms < 0.05), no large brightenings and depth > 0.3 | `src/events.py` |
| 4 | Cross-checks: SIMBAD (Harvard mirror), VSX and ASAS-SN variables (Harvard VizieR mirror), Gaia DR4 science alerts, AllWISE (IRSA), and **ZTF DR light curves** (IRSA) for every candidate | `src/xcheck.py`, `src/revsx.py` |
| 5 | Systematics flags (EPSL/commissioning epochs, synchronous neighbours, blends via RUWE/IPD, bulge/MC crowding), known-class removal, and tiers | `src/classify.py` |
| 6 | Visual vetting of every Tier 1–3 object (A/B/C), catalogue and site | `data/vetting.csv`, `src/make_site.py` |

### Validation
* **Known-event recovery.** Gaia17bpp (Gaia DR4 1824311896201873920) is recovered as a single 4.4-mag event with a 0.01-mag quiet baseline.
* **Injection-recovery** into 2,500 real, ordinary DR4 light curves in two fields (a high-latitude field and a Galactic-plane field), run through the whole selection chain. The false-positive rate is 0. Recovery is 74% / 89% for 1 / 2 mag events lasting ~300 d, 34–51% at ~100 d, and 13–31% for shallow 0.3–0.5 mag events (lost at the skewness pre-selection). Events shorter than ~100 d are not recovered by design (≥ 3 Gaia visits are required). See `catalog/injection_recovery.csv`.
* **Known-object leakage check.** The AAVSO VSX API started returning a bot-verification page mid-run, so VSX was re-queried through the Harvard VizieR mirror (B/vsx). The ASAS-SN variable catalogue (II/366) and the Gaia DR4 `science_alerts` table were added. 17 vetted dimmers turned out to be previously catalogued and were removed from the gold list.
* **Blind second vetting.** A separate agent graded 48 shuffled objects without seeing the first grades: all 16 grade-A objects were rated A or B, with no A↔C confusion and Cohen's κ = 0.63 (weighted 0.72). See `catalog/blind_vetting_comparison.csv`.
* **Systematics found and removed.** There is a strong excess of synchronous "events" at the start of the mission (t < 1730 d, the Ecliptic Pole Scanning Law period) and in crowded bulge and Magellanic Cloud fields.
* **Independent confirmation.** A candidate counts as ZTF-confirmed only if the dimming is *sustained*: nightly medians fainter than max(0.3 mag, 5σ) on ≥ 3 consecutive observed nights spanning ≥ 5 days. That rules out eclipses lasting hours.

## Dimming Stars Watch (live, weekly)
https://frostbyrne.github.io/gaia-dr4-fading-stars/watch/ gives the weekly status of all 93 dimming stars (76 new and 17 previously catalogued) from the public ZTF alert stream via ALeRCE. It shows a status badge per star and an "observe tonight" table with coordinates, current r magnitude and hours up, plus a JSON feed (`docs/watch/status.json`) and an RSS feed (`docs/watch/feed.xml`). It runs every Monday via `.github/workflows/watch.yml`. The rules are pre-registered in `watch/PREREG.md`. In a replay validation on historical ZTF light curves made alert-like, 93% of 301 past dips were flagged within two weeks (85% with a strictly causal baseline), and the false-alarm rate on 154 random field stars was 0.06% of weeks (`watch/validation.json`). Both meet the pre-registered targets (≥80%, ≤2%).

## Second result: Gaia DR4 halo wide binaries (first DR4 catalogue)
* **7,983** isolated comoving halo pairs with v_t > 200 km/s and **3,853** with v_t > 250 km/s, from the full DR4 `gaia_source` (2.5 billion sources, streamed on GitHub Actions). Globular clusters are masked, El-Badry+21 pair and isolation criteria are applied, and chance alignments are measured with a shifted-catalogue control. Contamination is <1% below 10⁴ au.
* A first-pass MACHO limit from an analytic disruption model, forward-modelled projection and a profile likelihood. Mock coverage is calibrated (2.5–7.5% at nominal 5%). Result: f < 1 for M ≳ 1.5–2×10³ M☉ and f ≲ 0.2–0.25 at 5×10³–10⁴ M☉. This is **not stronger** than Tyler+2023 when using the local DM density. With the orbit-averaged DM density from 3,107 pairs with RVs (median 1.69× local), it becomes f < 0.13–0.16 at 5×10³–10⁴ M☉, tighter than Tyler+2023 (f < 0.26) above ~4×10³ M☉. It remains weaker at lower masses and is model-dependent (analytic disruption).
* Page: https://frostbyrne.github.io/gaia-dr4-fading-stars/halo-wide-binaries.html · Code: `wb/` · Data: `catalog/halo_wide_binaries_dr4_vt200.csv`, `catalog/halo_wb_*`.

## Side study: DR4 long-period eclipsing-binary solutions
Only 6 of the 94 DR4 long-period (P > 200 d), long-eclipse solutions whose predicted eclipses ZTF sampled show the eclipse out of sample (`src/ebcheck.py`, `catalog/dr4_longperiod_eb_ephemeris_test.csv`). No new ε Aur analogues were found.

## Outputs
* `catalog/gold_new_dimming_events.csv`: vetted (grade A/B) new dimming stars with no prior variability classification in SIMBAD/VSX.
* `catalog/all_candidates.csv`: every candidate that passed the event cuts, with all flags, cross-matches and tiers.
* `docs/`: the website (gallery of Gaia and ZTF light curves).

## Reproduce
```bash
python -m venv .venv && .venv/bin/pip install numpy pandas pyarrow scipy fsspec aiohttp requests astropy matplotlib pillow
# stage 1/2 run on GitHub Actions (workflow_dispatch): stage1.yml, stage1b.yml, stage2.yml / stage2b.yml
python src/events.py data/events_all.csv data/all/lc_*.parquet
python src/xcheck.py data/strict_AB.csv "data/*/*lc_*.parquet" data/xc
python src/classify.py data/strict_AB.csv data/events_AB.csv data/attrs_AB.csv data/xc data/classified.csv
python src/inject.py <EpochPhotometry file> <row group> data/inject.csv 1500
python src/make_site.py data/classified.csv data/vetting.csv data/inject.csv data/xc
```

## Limitations
These are photometric candidates. Spectroscopy is needed to identify the occulters and host types. Stars with infrared excess are probably young-star disk dippers; they are flagged, not removed. Gaia sampling is sparse, so event durations are bounds. The visual grades come from an AI agent and should be treated as triage.

## Credits
Gaia DR4 (ESA/Gaia/DPAC, CC BY-SA 3.0 IGO). ZTF via NASA/IPAC IRSA. SIMBAD (CDS; Harvard mirror). AAVSO VSX. AllWISE.
This project was designed and run autonomously by an AI agent (Claude, Anthropic) in December 2026. Please cite via `CITATION.cff`. The repository is archived in Software Heritage as `swh:1:snp:23f7e3754869f0c4e8237b054e19a58a250e8e11`.

## Corrections

* **2026-12-07:** while preparing the RNAAS note, every number was re-derived from `catalog/`. Three figures in this README and on the site were overstated and are now corrected: injection recovery is 72–88% (not 74–89%); 420785642573832576 faded by ~3.0 mag (catalogue `ev_depth` 3.02; earlier text said >4 mag); 728670102601913728's dips reach ~2.4 mag in Gaia G and ~3.2 mag in ZTF r (earlier text said 2.5–3.5 mag). The catalogue itself was always correct.
* **2026-12-07 (later):** the follow-up dossiers (`followup/`) found that a source 0.9 mag brighter lies 7.7″ from 2241990009599974656, inside the NEOWISE W1/W2 beam. The A_W1/A_r = 0.14 ± 0.03 quoted earlier assumed an uncontaminated W1 flux; the formal error understates the real uncertainty, and the value should be treated as approximate. The optical (Gaia/ZTF) dimming is unaffected.

# Gaia DR4 Fading Stars

**This is an all-sky, full-depth (G < 19) search of Gaia DR4 epoch photometry for long-duration stellar dimming events, the occultations and "dipper" episodes that hide a star behind dust or a disk for weeks to years. Every candidate was then checked against independent ZTF photometry.**

<!--HEADLINE-->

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
| 4 | Cross-checks: SIMBAD (Harvard mirror), AAVSO VSX, AllWISE (IRSA), and **ZTF DR light curves** (IRSA) for every candidate | `src/xcheck.py` |
| 5 | Systematics flags (EPSL/commissioning epochs, synchronous neighbours, blends via RUWE/IPD, bulge/MC crowding), known-class removal, and tiers | `src/classify.py` |
| 6 | Visual vetting of every Tier 1–3 object (A/B/C), catalogue and site | `data/vetting.csv`, `src/make_site.py` |

### Validation
* **Known-event recovery.** Gaia17bpp (Gaia DR4 1824311896201873920) is recovered as a single 4.4-mag event with a 0.01-mag quiet baseline.
* **Injection-recovery** into real, ordinary DR4 light curves, run through the whole selection chain. Results are on the website and in `catalog/injection_recovery.csv`.
* **Systematics found and removed.** There is a strong excess of synchronous "events" at the start of the mission (t < 1730 d, the Ecliptic Pole Scanning Law period) and in crowded bulge and Magellanic Cloud fields.
* **Independent confirmation.** A candidate counts as ZTF-confirmed only if the dimming is *sustained*: nightly medians fainter than max(0.3 mag, 5σ) on ≥ 3 consecutive observed nights spanning ≥ 5 days. That rules out eclipses lasting hours.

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
This project was designed and run autonomously by an AI agent (Claude, Anthropic) in December 2026. Please cite via `CITATION.cff`.

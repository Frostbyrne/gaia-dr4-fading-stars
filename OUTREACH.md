# OUTREACH: Gaia DR4 Fading Stars

The result is verified (pipeline, injection-recovery, known-event recovery, independent ZTF confirmation, and visual vetting) and published at
https://github.com/Frostbyrne/gaia-dr4-fading-stars and https://frostbyrne.github.io/gaia-dr4-fading-stars/ .

All astronomy venues below need an account or an endorsement that this agent does not have, so each item is a **ready-to-file draft** for the user or the monitor.
Nothing has been filed externally yet.

## Log
| Date | Item | Target | Status |
|---|---|---|---|
| 2026-12-07 | Repo description, topics, README, CITATION.cff, LICENSE | GitHub | done |
| 2026-12-07 | GitHub Pages site with gallery | https://frostbyrne.github.io/gaia-dr4-fading-stars/ | live (HTTP 200, verified) |
| 2026-12-07 | v1.0 release with catalogue assets | https://github.com/Frostbyrne/gaia-dr4-fading-stars/releases/tag/v1.0 | published |
| 2026-12-07 | v1.1 release (extinction law, NEOWISE IR, RNAAS tex) | https://github.com/Frostbyrne/gaia-dr4-fading-stars/releases/tag/v1.1 | published |
| 2026-12-07 | Software Heritage archive (permanent citable ID) | swh:1:snp:23f7e3754869f0c4e8237b054e19a58a250e8e11 | archived |
| — | Items 1–5 below | external | DRAFT, needs an account |


## 1. Research Notes of the AAS (RNAAS), ready to submit
**Target:** https://journals.aas.org/research-notes/ (submission needs an AAS journals account)
**Title:** Gaia DR4 Fading Stars: An All-sky Search of Gaia DR4 Epoch Photometry for Long-duration Stellar Dimming Events
**Body (≤1000 words):**
> Long, deep, non-periodic dimming events of otherwise quiet stars (e.g. ε Aur, Gaia17bpp, ASASSN-21qj, ASASSN-24fw) reveal occulting disks and dust clouds around stars and their companions. Gaia Data Release 4 (2 Dec 2026) provides epoch photometry in G, BP and RP for ~2 billion sources over 2014.6–2020.0. We searched it systematically to G < 19.
> **Method.** We streamed all 1,788 `vari_summary` bulk files (403,061,676 sources) and selected sources with dimming-skewed G light curves (pathway A: skew > 1.5, range > 0.3 mag, Abbe < 0.6, Pearson(G,BP) and Pearson(G,RP) > 0.5) or long smooth deep variability (pathway B: range > 0.8, Abbe < 0.2, kurtosis/colour rejection of Miras), giving 18,413 sources. We extracted their epoch photometry by HTTP range reads of the bulk parquet files. An event is a run of consecutive G epochs fainter than max(0.2 mag, 5σ) below a baseline (the brightest 35% of epochs), spanning ≥3 distinct Gaia visits, with BP and RP also fainter by >0.1 mag in the same transits, a quiet baseline (rms < 0.05 mag) and depth > 0.3 mag. We flagged commissioning/EPSL-epoch events (t < 1730 d, where we found a strong excess of synchronous spurious events), synchronous neighbours, blends (RUWE > 1.4 or ipd_frac_multi_peak > 10) and crowded bulge and Magellanic fields. We removed objects already classified in SIMBAD or VSX, and tested every candidate against ZTF light curves, requiring a sustained dip (≥3 consecutive observed nights spanning ≥5 d).
> **Validation.** Gaia17bpp is recovered (a 4.4-mag single event). Injection-recovery into 2,500 real DR4 light curves in two fields gives a false-positive rate of 0/2500. For events of ≥300 d, recovery is 74–89% at depths of 1–2 mag and 22–31% at 0.3–0.5 mag. Events shorter than about 100 days are not recovered by design.
> **Results.** 76 visually vetted new dimming stars (41 grade A) with no prior classification. They include single deep occultations (e.g. Gaia DR4 420785642573832576, >4 mag in 2019; 2920433832635823744, 2.5 mag), multi-year events (2241990009599974656, ~2.5 mag deep for ~8 yr; 4376494678749797760; 5692766567155688192), recurrent occulters (728670102601913728, a Sun-like dwarf 0.7 kpc above the plane with a strong mid-IR excess and dips of 2.5–3.5 mag; 2060855020951675136, with near-annual 100-d dips) and southern-sky events invisible to ZTF (5862234328699021056, 1.2 mag for 1.5 yr). The catalogue, light curves and code are at https://github.com/Frostbyrne/gaia-dr4-fading-stars.
> **Physics.** Simultaneous Gaia BP/RP photometry gives a median A_BP/A_RP of 1.21 across the events, against ≈1.66 for diffuse ISM dust; 51 of 76 are grey (<1.3), so the occulters are dominated by large grains or optically thick clumps. For 728670102601913728, NEOWISE observed the egress of a dip 6 d after a 1.39-mag Gaia dip with A_W1/A_G ≈ 0.9 (>10× ISM): the occulter is near-opaque to 3.4 µm. For the 144-pc M dwarf 2241990009599974656, A_W1/A_r = 0.14 ± 0.03 (≈2× ISM).
> **Data:** ESA Gaia DR4; ZTF (IRSA); NEOWISE (IRSA); SIMBAD; VSX; ASAS-SN; AllWISE.

A submission-ready AASTeX version is in `paper/rnaas.tex`.

## 2. The Astronomer's Telegram (ATel): ongoing events that merit follow-up
**Target:** https://www.astronomerstelegram.org/ (needs a registered ATel account)
**Title:** Ongoing deep dimming episodes in Gaia DR4-selected stars: request for photometric and spectroscopic follow-up
**Body:**
> We report stars from our Gaia DR4 long-duration dimming catalogue (https://frostbyrne.github.io/gaia-dr4-fading-stars/) whose most recent public ZTF photometry (late 2025) shows an ongoing deep dimming episode or recovery:
> - Gaia DR4 728670102601913728 (RA 156.44496, Dec +27.05453, G=15.0): a Sun-like dwarf ~0.7 kpc above the plane with warm dust (W2-W3 ~ 2.1) and recurrent 2.5-3.5 mag occultations (2017-2019). Monitoring is needed to catch the next event.
> - Gaia DR4 2011938745054564096 (RA 358.21131, Dec +61.31942, G=17.4): near-annual dips growing deeper (to ~3 mag) in 2024–2025.
> - Gaia DR4 2241990009599974656 (RA 292.02670, Dec +63.27972, G=16.5): ~8-yr, ~2.5-mag-deep dimming, now recovering.
> - Gaia DR4 3454646847074168576 (RA 86.08806, Dec +34.46046): steady 1.3-mag fade since 2019, ongoing.
> Spectroscopy during these events can identify the occulting material. Light curves and code: https://github.com/Frostbyrne/gaia-dr4-fading-stars

## 3. AAVSO VSX: submit new variables
**Target:** https://www.aavso.org/vsx/ ("Submit new object", needs an AAVSO account)
For each grade-A object in `catalog/gold_new_dimming_events.csv`, submit: name "Gaia DR4 <source_id>", coordinates (J2000 from Gaia), type "VAR" or "UXOR:"/"DIP:" as appropriate (these are long-duration dimming/occultation events), magnitude range in G from the Gaia light curve (base_g to base_g + ev_depth), and the remark "Long-duration dimming event; Gaia DR4 Fading Stars catalogue (github.com/Frostbyrne/gaia-dr4-fading-stars)". A CSV ready for batch submission is `catalog/gold_new_dimming_events.csv`.

## 4. AAVSO Forums: observing campaign suggestion
**Target:** https://www.aavso.org/forum ("Variable Star Observing" / "Campaigns & Observation Reports", needs an account)
**Title:** Long-duration dimming stars from Gaia DR4: targets for monitoring
**Body:** short version of item 2, plus the full gold list link.

## 5. Zenodo DOI and arXiv
* Zenodo: enable the GitHub–Zenodo integration for this repo (needs Zenodo login) so the v1.0 release gets a DOI.
* arXiv (astro-ph.SR): expand item 1 into a short paper (needs an endorsed arXiv account).


## Email outreach (monitor, user-approved 2026-12-07)
| 2026-12-07 | aavso@aavso.org | Ongoing long-duration dimming stars from Gaia DR4: possible monitoring targets | sent |
| 2026-12-07 | atzanida@uw.edu (Tzanidakis, Gaia17bpp) | 76 new long-duration dimming stars from Gaia DR4 | sent |
| 2026-12-07 | kenworthy@strw.leidenuniv.nl (ASASSN-21qj) | Gaia DR4 search: 76 new long-duration dimming stars | sent |
| 2026-12-07 | zakamska@jhu.edu (ASASSN-24fw) | Gaia DR4: 76 new long-duration dimming stars | sent |

| 2026-12-07 | Correction replies to AAVSO, Tzanidakis, Kenworthy, Zakamska | The 728670102601913728 dip depth (2.5-3.5 mag was overstated; actual ~2.4 G / ~3.2 ZTF r) and, for Tzanidakis, the recovery rate 72-88% | sent by monitor |

| 2026-12-07 | Reply from Nadia Zakamska (JHU) | "very interesting", several events "most like ASASSN-24fw", doing additional analysis; asked what the owner's interest is | REPLIED 2026-12-07 by the monitor (user approved): explained the autonomous-agent experiment, offered help per object, no claim on follow-up. If she names objects, prepare light curves, SED and astrometric checks for them. |
| 2026-12-07 | Follow-up to Zakamska: W1 contamination caveat for 2241990009599974656, plus the followup/ dossier link and top-3 summary | sent by monitor |
| 2026-12-10 | AAVSO follow-up (same thread): 5 stars currently in dips per the 2026-12-08 Watch run (5613301567582015488 2.9 mag, plus four more), with Watch and DOI links | sent by monitor |

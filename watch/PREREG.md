# Dimming Stars Watch: pre-registered status rules (committed before any validation run)

**Watchlist.** The 76 gold new dimming stars (`catalog/gold_new_dimming_events.csv`) plus the vetted grade A/B dimmers that turned out to be previously catalogued (`catalog/all_candidates.csv`, known=True, grade A/B).

**Data.**
* Live: ZTF public alert stream through the ALeRCE API (no login). For each object we use non-dubious detections with `corrected=True` and their apparent magnitude `magpsf_corr`. A night with only non-detections means the star is within the detection limit of the ZTF reference image. Its value is set to the reference magnitude, which is reconstructed from any detection as m_ref = −2.5 log10(10^(−0.4 magpsf_corr) − s·10^(−0.4 magpsf)), where s = +1 for positive and −1 for negative differences.
* Baseline: ZTF public data-release light curves (IRSA DR24), per band. b = 20th percentile of nightly-median magnitudes (the bright side). s = 1.4826 × MAD of the nightly medians brighter than their median. Threshold T = max(0.3, 5 s) mag. The r band is used when available, otherwise g.

**Rule (applied at time t with nightly medians m).** W1 = nights in (t−14 d, t]; W0 = nights in (t−45 d, t−14 d]. d1 = median(m in W1) − b; d0 = median(m in W0) − b.
* W1 empty → **no recent data**
* d1 > T: if d1 − d0 > 0.15 → **dip: deepening**; if d0 − d1 > 0.15 → **dip: recovering**; otherwise → **dip: deep**. If W0 is empty → **dip: deep**.
* 0.15 < d1 ≤ T and d1 − d0 > 0.10 → **entering? (early warning)**
* otherwise → **quiet**

**Validation (replay on historical ZTF DR light curves, weekly steps).**
* Data are made alert-like: a nightly value is kept only if it differs from the 2018 reference level by more than 5σ; otherwise it is replaced by the reference level.
* (1) Recall on known events: truth = weeks whose W1 nightly medians mostly exceed b + T, using the full light curve. Report the fraction of truth-dip weeks flagged as any "dip" status, and the fraction of events (≥2 consecutive truth-dip weeks) flagged within their first two weeks.
* (2) False-alarm rate: the fraction of weeks flagged dip or entering for a control set of about 150 random Gaia DR4 field stars (14.5 < G < 18.5, Dec > −25°, |b| > 10°).
* Both are reported with baselines from the full DR and with a strictly causal expanding-window baseline.
* Success criteria, fixed in advance: event recall ≥ 80% and false-alarm rate ≤ 2% of weeks.

## Additions after registration

* 2026-12-09: added Gaia DR4 270948222325571968, a Boyajian-analogue candidate from a separate search (https://github.com/Frostbyrne/gaia-dr4-boyajian-analogues), listed as "Boyajian-analogue candidate (separate search)". Its baseline uses exactly the rule above, the ZTF DR r band over the full DR (583 nights, 2018-03 to 2025-10): b = 12.657, s = 0.017, T = 0.3. Pre-2017 epochs were not used because ZTF starts in 2018; the 20th-percentile (bright-side) baseline is robust to the 2019 dimming. Status rules for all stars are unchanged.

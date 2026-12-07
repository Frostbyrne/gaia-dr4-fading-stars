# Follow-up dossiers: ASASSN-24fw-like candidates

Prepared on 2026-12-07 for researchers comparing the Gaia DR4 long-duration dimming stars with ASASSN-24fw. Each subdirectory holds one candidate:
- `lightcurve.png` and `lightcurve.csv`: Gaia DR4 epoch G/BP/RP, ZTF g/r/i, and NEOWISE W1/W2 six-month visit medians;
- `colour_gaia.csv` and `colour_ztf.csv`: colour evolution through the dip;
- `sed.png` and `sed.csv`: archival SED;
- `neighbours_gaiadr3.csv`: astrometry and blend check;
- `summary.json` and `SUMMARY.md`: one-paragraph assessment with caveats.

The code is in `src/rank24fw.py` (ranking) and `src/dossier24fw.py` (dossiers).

## Comparison criteria: what ASASSN-24fw is

Taken from Forés-Toribio et al. 2025 (arXiv:2507.03080), Zakamska et al. 2025 (arXiv:2507.05367) and Shah et al. 2025 (arXiv:2511.02581):

| Property | ASASSN-24fw | How we score it |
|---|---|---|
| Depth | Δg = 4.12 mag | max(Gaia G dip, ZTF dip); hard cut ≥ 2 mag, full credit ≥ 3.5 |
| Duration | ~275 d, flat bottom ~200 d | Gaia event span 120–600 d full credit, 50–1000 d half |
| Isolation | >10 yr quiescent before; recurrences decades apart (1937, 1981) | ≤1 event in DR4 and quiet-phase rms < 0.03 mag |
| Colour | nearly achromatic: Δ(g−z) = 0.31 over 4.1 mag (~0.08 mag of colour per mag of dimming) | A_BP/A_RP ≤ 1.3 full credit (ISM-like dust is ~1.6–1.7) |
| IR excess | pre-event warm dust, L_IR/L* ≈ 0.5% (~1070 K and ~390 K) | catalogue IR-excess flag or W2−W3 > 1 |
| Host | main-sequence or slightly evolved F star | M_G 1.5–6.5 with BP−RP 0.4–1.6 full credit; K/M dwarfs half |

Blends and crowding (catalogue flags) and Gaia RUWE ≥ 1.4 zero the score. The score orders candidates for inspection only; it isn't a probability. The verdict column below reflects visual review of the full multi-survey light curves.

## Ranking and verdict

d(BP−RP)/dG is the Gaia colour change per magnitude of G dimming: about 0.08 for ASASSN-24fw and about 0.5 for ISM-like dust.

| # | Gaia DR4 source_id | Max dip (mag) | Time scale | d(BP−RP)/dG | IR excess (L_IR/L*) | Host | Verdict |
|---|---|---|---|---|---|---|---|
| 1 | [420785642573832576](420785642573832576/SUMMARY.md) | 3.0 (G and ZTF r) | single ~100 d event; quiet for ~10 yr either side | 0.20 | none detectable; W1 dims at minimum | M dwarf, 420 pc | **Best morphological analogue**, though with an M-dwarf host |
| 2 | [2061184560884198784](2061184560884198784/SUMMARY.md) | 2.7 G (≈3.7 in one ZTF r point) | single, weeks to ~2 months | **0.09** (greyest) | no clean NEOWISE | late K / early M dwarf, 1.5 kpc, Galactic plane | Grey and isolated, but short and poorly sampled |
| 3 | [728670102601913728](728670102601913728/SUMMARY.md) | 2.4 G / 3.2 ZTF r | recurrent weeks-long dips, ~yearly | 0.14 | **W3, ≈0.7%** (cf. 24fw ≈0.5%) | G/K dwarf, 810 pc, b = +58° | Sun-like host with warm dust and grey dips; recurrent, unlike 24fw |
| 4 | [6847340813826419200](6847340813826419200/SUMMARY.md) | 3.4 G | single onset 2019, still ~2 mag faint in 2022 | 0.77 (chromatic) | none | F/G, slightly evolved, ~4 kpc | Isolated and deep on a very quiet star, but chromatic and multi-year |
| 5 | [2241990009599974656](2241990009599974656/SUMMARY.md) | 2.3 ZTF r | ~8 yr fade, recovering in 2025 | 0.26 (ZTF g−r flat) | W3/W4, ≈1.4% | M dwarf, 144 pc | Grey into the IR, but decade-scale |
| 6 | [3002178570789362432](3002178570789362432/SUMMARY.md) | 4.4 ZTF | irregular, 10 events | 0.28 | very large, ≈0.4 | young star, RUWE 1.74 | UX Ori type: contrast case, not an analogue |
| 7 | [2011938745054564096](2011938745054564096/SUMMARY.md) | 2.5 ZTF r | ~annual, deepening | 0.62 | huge (likely embedded or blended) | reddened, 3.4 kpc | Not an analogue; worth monitoring |
| 8 | [5597923523081276928](5597923523081276928/SUMMARY.md) | 2.1 ZTF g | slow 2018–2021 | 1.22 | none | K star, blended (5.1″ neighbour, ΔG = −0.24) | Low confidence |

The full automated ranking of all 76 gold stars is in `ranking_24fw.csv`.

## Caveats (all objects)

- The SED fit is a single blackbody fitted below 2.5 µm with no extinction correction. Its temperature is a colour temperature, not T_eff, and the IR-excess fractions are order-of-magnitude estimates. Archival photometry (2MASS 1998–2001, AllWISE 2010, Pan-STARRS 2010–2014) predates the events, so it samples the quiescent star.
- ATLAS forced photometry needs an account and was not used. ASAS-SN Sky Patrol was not queried. Both would fill the southern and post-2022 gaps, especially for 6847340813826419200 (Dec −26°).
- ZTF light curves use `catflags = 0` only. Points near the survey limit, where the deepest dips fall, are noisy.
- NEOWISE values are six-month visit medians with `cc_flags` starting `00`. The 6″ beam includes neighbours within ~6–8″; see each `neighbours_gaiadr3.csv`.
- None of these stars has spectroscopy.

Data: Gaia DR4 epoch photometry (ESA/Gaia/DPAC), ZTF via IRSA, NEOWISE-R and AllWISE via IRSA, 2MASS via IRSA, Pan-STARRS1 DR2 via MAST, and Gaia DR3 for neighbours. Catalogue DOI: [10.5281/zenodo.24943346](https://doi.org/10.5281/zenodo.24943346).

*Prepared by an AI agent (Claude, Anthropic) for the repository owner. Every number above is reproducible with `src/dossier24fw.py`.*

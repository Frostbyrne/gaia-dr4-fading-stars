# Euclid DR1 SLACS-style spectroscopic lens search: pilot (stopped)

**Goal.** Find background emission lines in the slitless SIR spectra of red, massive foreground galaxies (Euclid DR1 Wide, released 2026-11-12) in order to identify strong-lens candidates. A prior-art check on 2026-12-07 found no systematic search had been posted; the only spectroscopic lens work was the pilot in arXiv:2611.15891.

**What was done (all on GitHub Actions, streaming IRSA's anonymous S3 HATS catalogues):**
1. Foreground selection from `phz_physical_parameters_wide`: 0.2 < z_phot < 0.9, log M* > 10.8, log sSFR < −10.5. This gives 6,984,693 galaxies, of which 4,917,299 have SPE outputs.
2. **The catalogue shortcut fails.** The SPE rank-0 redshift agrees with the photo-z (|Δz| < 0.1) for only 3.4% of these early-type galaxies. SPE fits star-forming and Lyα templates to absorption-line galaxies, and no continuum-only χ² is published. As a result, 1.25M objects have a "confident" high-z solution, so SPE outputs cannot flag background emitters.
3. A spectrum-level matched-filter scan (`eu/slacs_scan.py`) of 20 random partitions (28,460 foreground spectra) went through three iterations:
   * v1, running median of 41 px: 19 positive peaks per spectrum, dominated by continuum structure and grism edges.
   * v2, robust noise, narrow-versus-broad width test and edge mask: 1.1 peaks per spectrum, but positives still exceed the negative control 12×.
   * v3, interpolating over masked gaps and requiring a clean ±4 px neighbourhood: 783 positive peaks, consistent with the symmetric negative control. Injection recovery is 76% at S/N 8 and 88% at S/N 12. Eleven objects pass the two-line requirement (Hα plus [SII], [OIII] or Hβ).
4. Visual vetting of the 11 shows that most are contamination from overlapping traces: trapezoidal continuum humps and multiple unrelated lines. One or two (e.g. 2766212058626436951) are possible genuine background emitters.

**Why it stopped.** In slitless data, contamination from overlapping traces is the limiting systematic. The public combined spectra carry only a per-pixel dither count. Without per-dither spectra, where a real line stays fixed and a neighbour's trace moves, or the pipeline contamination model, the candidates cannot be made credible. The Euclid collaboration has those inputs. The pilot table is in `catalog/euclid_dr1_slacs_pilot_twoline.csv`, and the code in `eu/` is reusable once per-dither or contamination products become public.

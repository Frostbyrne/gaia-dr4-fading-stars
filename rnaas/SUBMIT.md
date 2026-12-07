# Submitting the RNAAS note: what's left for you

Everything is ready. You only need to log in, paste and upload, which takes about 10 minutes.

## Where
1. Go to https://journals.aas.org/research-notes/ and click **Submit**. That opens the AAS Journals peer-review system (PeerTrack).
2. Log in or create a free AAS Journals author account. RNAAS has **no publication charge for authors and needs no endorsement**. It's moderated by the lead editor, not peer reviewed.
3. Choose journal **Research Notes of the AAS**.

## Form fields (copy and paste)
- **Title:** Gaia DR4 Fading Stars: 76 New Long-duration Stellar Dimming Events from an All-sky Search of Gaia DR4 Epoch Photometry
- **Article type:** Research Note
- **Authors:** James Byrne, Independent researcher (sole and corresponding author)
- **Abstract:** paste the `abstract` block from `rnaas.tex` (144 words; the limit is 150).
- **Keywords (UAT):** Variable stars (1761); Occultation (1148); Circumstellar dust (236); Astronomy data analysis (1858)
- **Subject area / editor:** Stellar astrophysics (any subject is fine; RNAAS is moderated by Chris Lintott)
- **AI use question (if asked):** Yes. The disclosure is in the Acknowledgments, worded per the IOP Publishing / AAS policy template.
- **Data availability:** https://github.com/Frostbyrne/gaia-dr4-fading-stars (Zenodo DOI 10.5281/zenodo.24943346; Software Heritage swh:1:snp:23f7e3754869f0c4e8237b054e19a58a250e8e11)
- **Cover note:**
  > This Research Note reports 76 new long-duration stellar dimming events from an all-sky search of Gaia DR4 epoch photometry, released on 2 December 2026, along with injection-recovery validation and a grey-extinction result. Several events may still be ongoing and could benefit from prompt follow-up. The analysis pipeline, catalogue and all validation outputs are public. As stated in the manuscript, the analysis and drafting were done with an AI assistant, and I have reviewed the results and take responsibility for the content.

## Files to upload
- `rnaas.tex` (manuscript source)
- `references.bib`
- `fig1.pdf` (the single figure; RNAAS allows one figure or one table)
- `rnaas.pdf` (compiled preview, committed in this folder; CI rebuilds it on every change to `rnaas/`, see the **rnaas-pdf** artifact at https://github.com/Frostbyrne/gaia-dr4-fading-stars/actions/workflows/rnaas.yml)

## Checklist
- [ ] Main text under 1,500 words (it's about 900) and abstract under 150 words (144)
- [ ] One figure, no table
- [ ] AASTeX 7 (`aastex701`), aasjournalv7 bibliography
- [ ] AI disclosure in the Acknowledgments (IOP/AAS template)
- [ ] **Replace the placeholder `\email{REPLACE-WITH-YOUR-CONTACT-EMAIL@example.org}` in `rnaas.tex`** with the address you want published. AASTeX 7 refuses to compile without an author email, and I didn't put a personal address in a public repo.
- [ ] The author name and affiliation are how you want them to appear (edit the `\author` / `\affiliation` lines if not)
- [ ] After acceptance: add the RNAAS DOI to the repo README and CITATION.cff

Notes on how this package was built: the RNAAS limits come from journals.aas.org/research-notes (1,500 words, a single figure or table, abstract required) and the AASTeX guide (abstract at most 150 words for RNAAS). The AI policy is IOP Publishing's journal ethics policy, which AAS journals follow (a separate disclosure statement in the Acknowledgements). Every number in the note was re-derived from `catalog/` (summary.json, extinction_law.csv, injection_raw_field*.csv, ir_extinction_best.csv) on 2026-12-07.

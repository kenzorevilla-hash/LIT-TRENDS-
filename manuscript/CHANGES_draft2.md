# Manuscript draft 2: change log

Draft 2 resolves every TODO, [REF] and [verify] marker from draft 1 that could be resolved from the data, PubMed and the literature. The rest need the author's input, the mentor's decision or the dual review, and are **highlighted in yellow** in the DOCX.

## Files

| File | What it is |
|---|---|
| `manuscript_draft2.docx` / `.pdf` | The manuscript (17 pages) |
| `Supplementary_material_draft2.docx` / `.pdf` | Tables S5b, S5c, S6 (layout), S7 and S8; Appendices A (BIBLIO), B (PRISMA-S) and C (literature search) |
| `analysis/*.py` | Scripts for the new analyses (see "Reproduce" below) |
| `outputs/*.csv`, `*.json`, `*.txt` | Their outputs |

## The TODOs and how each was resolved

| Where | Draft 1 marker | Draft 2 | Status |
|---|---|---|---|
| Abstract | Add PPV from the validation sample | Not possible yet: every reviewer column in the Validation_Sample sheet is empty. The abstract reports recall only. | **Needs review** |
| Abstract | Trim to about 250 words | 247 words. Adds the result without metastases and the trend tests. | Done |
| §1.2 | [REF] Stupp; review of approved therapies; Vanderbeek 2018 [verify] | Refs 1–6, all checked in PubMed. Vanderbeek 2018 confirmed (Neuro Oncol 2018;20:1034–43). | Done |
| §1.2 | [REF] prior neurology bibliometric studies; TODO literature search | Refs 7–13 | Done |
| §1.3 | Confirm the knowledge gap with a literature search | Five PubMed strategies run on 13 Dec 2026; 426 unique records screened; no study does this comparison. Appendix C. | Done |
| §2.1 | Confirm your institution does not require an IRB determination | Statement drafted (public bibliographic records, not human subjects research). | **Author must confirm** |
| §2.8 | Complete the review; report PPV with Wilson CI and Cohen's κ | Method written in full. `analysis/score_validation.py` computes PPV, Wilson CIs and κ, and refuses to report until every record has a final answer. The review itself has not been done. | **Needs review** |
| §2.9 | Confirm the primary outcome with your mentor | **Proposed:** the primary outcome is now the share of neurology trial publications, the outcome that carries the pooled contrasts, joinpoint and sensitivity analyses. Translational intensity is now secondary. | **Mentor must confirm** |
| §3.3 | [REF Kim 2000] | Ref 20 (Kim HJ et al., Stat Med 2000) | Done |
| §3.4 | Add a formal test of change between periods | Cochran–Armitage test across the five periods [21,22], plus χ² test of 2000–12 vs 2013–25. Table S7, §4.7. | Done |
| §3.6 | Public repository or DOI | GitHub link added. A Zenodo DOI is minted from a release. | **Author: deposit and mint DOI** |
| §4.9 | PPV and κ from the validation sample | Highlighted placeholder, with instructions | **Needs review** |
| §6.2 | [REF] for each statement; [REF] for single-arm designs | Refs 26–34 | Done |
| §6.4, limitation 2 | Report PPV | Rewritten to point to the precision sample (Table S6) | PPV pending |
| §6.4, limitation 6 | Consider a sensitivity analysis without metastases | Run (see below); text updated | Done |
| §8.1 | Funding, COI, ethics, data, code, CRediT, AI tools, acknowledgements | All drafted. Each item the author must confirm is highlighted. | **Author must confirm** |
| §8.3 | Table S6 | Layout in the supplement; values filled by `score_validation.py` | Values pending |
| §8.3 | BIBLIO and PRISMA-S checklists | Completed: Appendices A and B | Done |
| §8.4 | References marked [verify] | All 34 references checked: 25 against their PubMed records, the 3 NLM pages online, and Wilson 1927, Cohen 1960, Newey–West 1987, Benjamini–Hochberg 1995, Cochran 1954 and Armitage 1955 against their DOIs | Done |
| §8.5 | Run the extra sensitivity analyses | Run: Tables S5b and S5c, §3.5, §4.8 | Done |

## New results (all reproduced from the v2 workbook or re-queried in PubMed)

Before adding anything new, the existing Table 2 APCs, the pooled contrasts, Table 3 and the neuro-oncology annual L5 counts were reproduced exactly from the workbook and PubMed.

**Sensitivity analyses.** Neuro-oncology's share of neurology trials, APC % per year (95% CI):

| Analysis | Result |
|---|---|
| Main | −1.37 (−2.10 to −0.62) |
| Without CNS metastases (MeSH or text) | −1.93 (−2.78 to −1.07) |
| Without CNS metastases (MeSH subheading only) | −1.61 (−2.42 to −0.79) |
| With pituitary neoplasms added | −1.52 (−2.17 to −0.87) |
| Neuromuscular without exclusions | Neuro-oncology unchanged; neuromuscular share +1.06 (0.70 to 1.43) |

- CNS-metastasis trials are 854 of 4,544 neuro-oncology trial publications (18.8%), rising from 14.4% in 2000–04 to 23.2% in 2020–25.
- In every variant, stroke and neuromuscular grew faster than neuro-oncology on share of trials, and stroke, neuromuscular and dementia on trials per primary article (FDR ≤ 0.045). No field grew significantly slower than neuro-oncology.

**Trend tests** (Table S7):

| Measure | Change | Cochran–Armitage |
|---|---|---|
| Early-phase share | 33.2% → 38.4% | p = 0.043; the two-halves χ² is not significant, p = 0.26 |
| Late-phase share | 11.2% → 18.2% | p < 0.001 |
| Phase stated | — | p < 0.001 |
| Randomised | — | p < 0.001 |
| Registered | — | p < 0.001 |

## Other corrections (not marked TODO in draft 1)

- **Table 3.** The late-phase column counted phase III/IV (2 publications, 2022 and 2024), but its header said "II/III or III". The header now says "Phase II/III, III or III/IV", and a p-for-trend row has been added.
- **Key findings.** Items 2, 3, 4 and 6 were reworded so that each matches the numbers: a "doubled per year" phrasing was corrected, and the late-phase definition now includes III/IV (a rise from about 7 to 19 late-phase publications per year).
- **Abstract and conclusions.** Draft 1 said the portfolio was "becoming earlier-phase". The trend tests show the opposite for late-phase, randomised and registered trials, so the text now says trials are "increasingly randomised, registered and late-phase". Neuro-oncology is still the most early-phase field (33.9% vs 14.0–24.3%), so the title holds.
- **§3.5.** The April 2022 move to automated indexing is now cited [23,24], and the 2024 MTIX indexer is added [25].
- **§6.2.** "Cost" was replaced with "long, operationally difficult trials", which the cited sources support.
- **§4.1.** The Figure S1 note is now a sentence.

## Still needed from the author (highlighted in the DOCX)

1. **Precision review.** Two reviewers fill in the 300 records in the Validation_Sample sheet; an adjudicator resolves disagreements. Then run the following command and put the PPVs and κ in the abstract, §4.9, limitation 2 and Table S6:
   ```
   python manuscript/analysis/score_validation.py NeuroTrials_2000_2025_DRAFT_v2.xlsx table_S6.csv
   ```
2. **Primary outcome.** Confirm the proposed change (§2.9) and the title with your mentor.
3. **Declarations.** Author block, funding, competing interests, CRediT roles, acknowledgements, AI-use disclosure (check the target journal's policy) and the ethics determination.
4. **Deposit.** Commit the v2 notebook and `v2_outputs/` to the repository, publish the record-level workbook with the abstract column removed (abstracts are copyrighted), make a release, archive it on Zenodo and add the DOI to §3.6 and §8.1. The data and code availability statements are true only after this.
5. **Secondary analyses of trials.** Decide whether they count, and apply the decision through the workbook's `include_final` column.
6. **Target journal.** Choose it and trim to its word limit. The main text is about 3,980 words.
7. **Final extraction date.** If the notebook is re-run, update "13 December 2026" everywhere, including PRISMA-S item 13.

## Reproduce

Each script takes the path to the v2 workbook. PubMed responses are cached in `analysis/.pubmed_cache/`, which git ignores.

```
cd manuscript/analysis
python extra_sensitivity_queries.py NeuroTrials_2000_2025_DRAFT_v2.xlsx   # PubMed counts, analyses 5–7
python extra_sensitivity_models.py  NeuroTrials_2000_2025_DRAFT_v2.xlsx   # Tables S5b, S5c
python phase_design_trend_tests.py  NeuroTrials_2000_2025_DRAFT_v2.xlsx   # Table S7
python literature_search.py                                               # Appendix C
python score_validation.py          NeuroTrials_2000_2025_DRAFT_v2.xlsx   # Table S6, after the review
```

Environment: Python 3.13.18, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, statsmodels 0.15.0.

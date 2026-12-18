# Methods review: *Neuro-Oncology as the Fastest Translating Neurology Subspecialty* (v1 notebook) and the v2 revision

Reviewed file: `AAN_Neuro_Oncology_as_the_Fastest_Translating_Neurology_Subspecialty_…PubMedLiterature,_2000–2025.ipynb` (22 cells).
All numbers below come from live PubMed / ClinicalTrials.gov queries run on 2026-12-13, not estimates.
The revised analysis is `AAN_NeuroOnc_Translation_v2.ipynb` (executed, with outputs) in this folder.

---

## Bottom line

**The fixes are done and the counts are now in the hundreds. The catch: the corrected data do not support the current title.**

1. **Counts (items 2–3).** v1 counted every PubMed record that carried a brain/CNS-tumour heading *anywhere*, or used the words
   glioma/glioblastoma/meningioma, including case reports, reviews, letters, lab papers and non-English records. The v2 primary outcome is
   **clinical-trial publications in which a CNS tumour is a major topic** (layer L5, §3). For neuro-oncology that is
   **106–220, mean 175 per year**, in the hundreds as your mentor expected.
2. **Top 5 (item 2)** by a rule fixed in advance (largest primary research output): Vascular/Stroke, Cognitive/Dementia, Neuro-oncology,
   Neuromuscular, Movement Disorders (§2).
3. **Search terms (items 3–4).** MeSH only, Major Topic, identical filters for every arm, every descendant of every heading audited, exclusions
   enumerated positively instead of free-text `NOT`s, and every query machine-checked against PubMed's "term not found" warnings (§3.3, §4,
   `search_strategy_v2.md`).
4. **PRISMA (item 1).** v1's diagram was hard-coded numbers for steps that never ran, and it listed a database that was never queried. It is replaced
   by a flow diagram computed from the pipeline, reported against BIBLIO and PRISMA-S (§1).
5. **Spreadsheet (item 5).** One master sheet, one row per publication, subspecialty as TRUE/FALSE columns, one mutually exclusive phase
   per record. A draft built from the current terms is in `v2_outputs/` (§5).
6. **Neurocritical care zeros (item 7).** An invalid MeSH term (`"Intensive Care"[MeSH]`) that PubMed silently dropped, so v1's
   neurocritical care was only the phrase "neurocritical care". Most of those papers are reviews and editorials, so the phase counts were 0, and the
   100% stacked plot drew 0/0 as gaps (§7).
7. **Results (item 6).** Under the corrected definitions, neuro-oncology's share of all neurology trial publications **fell** by
   1.37%/yr (95% CI 0.62 to 2.10), its trial publications per primary research article fell fastest of the five (-5.96%/yr), and stroke is the
   only field whose trial share rose. This holds in every sensitivity analysis. What *is* distinctive: neuro-oncology's
   *research* output share grew (+1.03%/yr), and it has by far the most early-phase trial portfolio (34% of phase-labelled trial
   publications are phase 0/I/I-II, vs 14–24% elsewhere). **"Fastest translating" should not go into an abstract.** Alternative titles are in §6(h).
8. **Before submission:** two people fill in the 300-record validation sample (precision), confirm with your mentor that "100s" meant
   trial publications, decide how to treat secondary analyses of trials, and re-run the notebook to freeze the extraction date.


---

## Findings: where neuro-oncology is growing or leading

All figures use the corrected v2 definitions (MEDLINE, MeSH Major Topic, 2000–2025). Period counts come from
`v2_outputs/trial_publications_master.csv`. The last period (2020–25) is **6 years**, so per-year rates are given where they matter.

### F1. Neuro-oncology research output grew faster than neurology as a whole
* Primary research articles (layer L4) rose from **1,231 in 2000 to 5,465 in 2025 (×4.4)**, against ×3.6 for all neurology.
* Neuro-oncology's share of all neurology primary research rose from **7.7% to 9.5%**: **+1.03% per year (95% CI 0.76 to 1.31, p < 0.001)**.
* That is the **second-fastest share growth of the five** (Stroke +1.15%/yr; Dementia +0.88%; Movement +0.07%; Neuromuscular −0.57%).
* The result holds in every sensitivity analysis (§6d), so it is not an artefact of COVID years, 2025 indexing lag or automated indexing.

### F2. Neuro-oncology has the most early-phase (first-in-human) trial portfolio in neurology
* **34% (95% CI 32–36%)** of phase-labelled neuro-oncology trial publications are phase 0, I or I/II, against 14–24% in the
  other four (Stroke 14%, Neuromuscular 20%, Dementia 24%, Movement 24%).
* The early-phase lead is stable over time (33% in 2000–12, 35% in 2013–25), while Stroke's fell from 21% to 11%.
* Early-phase publications grew in absolute numbers too: 104 in 2000–04 (≈21/yr) → 236 in 2020–25 (≈39/yr).
* **Phase I** publications alone roughly doubled, from 73 (≈15/yr) to 174 (≈29/yr).

### F3. Late-phase (phase III) output is rising
* Phase III and II/III publications rose from **35 in 2000–04 (≈7/yr) to 112 in 2020–25 (≈19/yr), about ×2.7**.
* Among phase-labelled trials, the phase III / II/III share rose from **12% (2000–12) to 18% (2013–25)**.
* So the pipeline is filling at both ends: more first-in-human trials *and* more confirmatory trials.

### F4. Trial design quality is improving
* Randomised trials rose from **17% of neuro-oncology trial publications in 2000–04 to 37% in 2020–25**, more than doubling the share.
  In counts: 118 → 353 (≈24/yr → ≈59/yr).
* Trial-registry linkage (an NCT number in the record) rose from **0% in 2000–04 to 45% in 2020–25**, higher than the comparators'
  2013–25 average (21–29%).

### F5. Neuro-oncology reports trial phase far more transparently than the rest of neurology
* **59% of neuro-oncology trial publications state a phase** (2013–25), up from 45% (2000–12).
* The other four state a phase in only 5–25% of trial publications.
* This makes neuro-oncology the most traceable field from bench to bedside, and it is why the phase analyses (F2, F3) are most reliable for neuro-oncology.

### F6. Neuro-oncology's trial output is steady, and the most cleanly retrieved
* Trial publications are flat at **106–220 per year (mean 175)**: APC +0.37%/yr (95% CI −1.21 to 1.97). There is no absolute decline.
* Neuro-oncology has the **highest recall against ClinicalTrials.gov (73%, stable at 75% → 72%)**, and very little overlap with other
  fields (at most 27 shared records, with Stroke). Its counts are the most trustworthy of the five.

### How to present these honestly
Pair them with the main result: the **share** of neurology trial publications and trials per research article fell
(§6a). Together they tell one coherent story:

> *Neuro-oncology research grew faster than most of neurology, and its trials became earlier-phase, more often randomised,
> registered, and late-phase. But total trial output did not grow with the research base: a translation gap, not a slowdown.*

Pick the headline outcome with your mentor **before** finalising, state it as the primary outcome, and report the others as secondary.

---

## 1. PRISMA: is it a proper PRISMA, and does it serve the objective?

**Verdict: no, in its current form.** It is not a proper PRISMA diagram and would not survive peer review.

| Problem in v1 cell 1 | Why it matters |
|---|---|
| Every number is a hard-coded placeholder (`'pubmed': '1,245,678'`, `'val_excluded': '43'`, …). None comes from the pipeline. Even the internal arithmetic fails: the 43 "validation exclusions" are never subtracted (1,216,428 records both before and after). | A flow diagram with invented numbers is a research-integrity problem if it reaches an abstract or poster. |
| Lists **ClinicalTrials.gov (n = 12,450)** as a source, but the notebook never queries ClinicalTrials.gov. | Reports a data source that was not used. |
| Boxes for "duplicates removed", "multi-subspecialty overlap removed", "automated filters (non-English, retracted, errata)" and "validation sample (n = 2,000), 43 excluded". | None of these steps exists in the code. Count queries on one database produce no duplicates, overlaps were never resolved, no language or retraction filter was applied, and no validation was done. |
| Validation drawn as an exclusion step. | A validation sample estimates **precision**. Excluding 43 errors from a 2,000-record sample does not remove the errors from the other 1.2 million records. |
| Phase boxes ("Phase I / I-II", II, III) sum to the trial box. | v1's phase filters overlap: one record can match I, II and III, and the filters also match reviews. |
| Uses PRISMA 2020 as if this were a systematic review. | PRISMA 2020 is for systematic reviews (records screened by humans for eligibility). A bibliometric count study should report against **BIBLIO**, the reporting guideline for bibliometric reviews of the biomedical literature ([Montazeri et al., *Syst Rev* 2023;12:239](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10722750/); [checklist](https://www.equator-network.org/reporting-guidelines/preliminary-guideline-for-reporting-bibliometric-reviews-of-the-biomedical-literature-biblio-a-minimum-requirements/)), and document searches per **PRISMA-S** (search reporting). |

**Is a flow diagram effective for this objective?** Yes, as long as it shows how the analytic sample was derived
*for this question*: from "everything tagged with the disease" down to "clinical-trial publications in which the disease is
a central topic". The v2 notebook draws this from computed numbers (PRISMA Flow Diagram section, `v2_outputs/flow_diagram.png`):

| Flow box | Filter | Neuro-oncology | removed | Union of top 5 (unique records) | removed  |
|---|---|---|---:|---|---|
| Identified | Any MeSH heading of the subspecialty definition, publication date 2000–2025 (L0) | 152,208 |  | 900,183 |  |
| Disease is a central topic | MeSH **Major Topic** (L1) | 137,338 | −14,870 | 794,516 | −105,667 |
| Human studies | + `humans[mh]` (L2) | 131,233 | −6,105 | 723,371 | −71,145 |
| Primary research | − 24 non-research publication types: reviews, meta-analyses, case reports, letters, comments, editorials, guidelines, protocols, errata, retracted… (L3) | 81,267 | −49,966 | 439,237 | −284,134 |
| English | + `english[la]` (L4) → **denominator: primary research output** | 78,199 | −3,068 | 417,113 | −22,124 |
| Clinical-trial publications | + `"Clinical Trial"[pt]` (L5) → **analytic sample** | 4,547 | −73,652 | 31,835 | −385,278 |
| Record level | Full records fetched and assigned to their issue year (records whose issue year falls outside 2000–2025 dropped) | 4,531 | −16 | 31,594 | −241 |
| *Validation (side box, not an exclusion)* | Stratified random sample, two reviewers: precision (PPV) with 95% CI | 60 sampled |  | 300 sampled | *pending review* |

Changes made: (1) every box is computed; (2) each exclusion step corresponds to one query filter; (3) the registry box is
removed (ClinicalTrials.gov is now used only to estimate recall, and is reported as such); (4) validation is a dashed side
box reporting precision (PPV, with 95% CI) from a stratified sample, not an exclusion; (5) overlap between subspecialties is
reported, not "removed".

---

## 2. Trimming to the top 5 subspecialties

"Top 5" needs a stated rule, otherwise a reviewer will ask why these five. Rule used, fixed before looking at
results: **the five largest subspecialties by cumulative 2000–2025 primary research output (layer L4, defined below), under
the corrected MeSH definitions.**

Cumulative 2000–2025, corrected definitions:

| Rank | Subspecialty | L1 major-topic records | **L4 primary research (ranking metric)** | L5 trial publications | Top 5 |
|---|---|---:|---:|---:|---|
| 1 | Vascular/Stroke | 267,331 | **135,722** | 12,818 | ✓ |
| 2 | Cognitive/Dementia | 166,713 | **97,578** | 5,492 | ✓ |
| 3 | Neuro-oncology | 137,338 | **78,199** | 4,547 | ✓ |
| 4 | Neuromuscular | 143,714 | **62,992** | 4,640 | ✓ |
| 5 | Movement Disorders | 112,202 | **59,076** | 5,141 | ✓ |
| 6 | Epilepsy | 98,898 | **46,992** | 2,922 |  |
| 7 | Neuroimmunology | 90,539 | **44,762** | 4,069 |  |
| 8 | Sleep (neurologic) | 46,664 | **29,847** | 3,711 |  |
| 9 | Headache | 28,279 | **14,243** | 2,647 |  |

* Result: **Vascular/Stroke, Cognitive/Dementia, Neuro-oncology, Neuromuscular, Movement Disorders**. Neuro-oncology
  makes the top 5 on its own; it did not have to be forced in.
* **Neurocritical care cannot be ranked like the others.** It is a care *setting*, not a disease category, so
  no MeSH disease branch defines it. With a defensible definition (acute brain-injury condition as major topic AND a
  critical-care MeSH term) it yields 4,655 major-topic records over 26 years and about 10 trial publications a year. See §7.
* Sleep is defined without sleep-related breathing disorders (obstructive sleep apnoea belongs mainly to pulmonology/ENT).
  With them, sleep would be larger, but it would no longer measure neurology output.

---

## 3. Why the counts were 5,000–20,000, and the fix

### 3.1 Diagnosis

The v1 counts are not "wrong". They answer a much broader question than the study asks. v1's neuro-oncology string
retrieves **every PubMed record carrying a brain/CNS-tumour heading anywhere, plus every record with glioma / glioblastoma /
meningioma in the title or abstract.** Decomposition of v1's neuro-oncology count (live PubMed):

| Slice of v1 neuro-oncology count | 2000 | 2010 | 2020 | 2024 |
|---|---:|---:|---:|---:|
| **Total (v1)** | 3,917 | 7,237 | 12,641 | 13,041 |
| …found **only** by free-text `[tiab]` terms (no CNS-tumour MeSH) | 522 | 1,286 | 4,303 | 4,494 |
| …records with no Humans/Animals tag (non-MEDLINE / not yet indexed / in vitro) | 45 | 220 | 2,266 | 2,945 |
| …Case reports | 1,142 | 1,862 | 1,776 | 1,327 |
| …Reviews / systematic reviews / meta-analyses | 612 | 979 | 2,049 | 2,294 |
| …Letters / comments / editorials / news | 190 | 520 | 602 | 607 |
| …Non-English | 535 | 474 | 208 | 211 |
| …Clinical Trial [pt] | 183 | 264 | 241 | 180 |

Five drivers:

1. **No restriction on publication type**: case reports, reviews, letters, editorials, errata and basic science all count.
2. **`[MeSH]` = any heading, exploded.** A lung-cancer paper that mentions brain metastasis as a minor heading counts as
   neuro-oncology. Using **Major Topic** (`[majr]`) requires the disease to be a central subject of the paper.
3. **Free-text terms for neuro-oncology only.** `glioma[tiab]` etc. add ~4,300 records/yr, including U87/C6 "glioma cell"
   lab papers and records never indexed for MEDLINE. **This also biases the comparison.** PubMed's non-MEDLINE share grew
   from 9% (2000) to 42% (2025), and only neuro-oncology could retrieve those records, so its growth was inflated
   relative to the MeSH-only comparators.
4. **Broad MeSH branches.** "CNS Neoplasms" includes pituitary adenomas; "Neuromuscular Diseases" includes fibromyalgia,
   chronic fatigue syndrome, diabetic foot ulcers and polio-vaccine trials (via Poliomyelitis); "Cerebrovascular Disorders" includes Fabry disease and giant-cell arteritis.
5. **Year double counting.** `datetype="pdat"` matches both the electronic and the print date, so ~11% of all records
   (~17% of trial records) were counted in two consecutive years.

### 3.2 The fix: a layered unit of analysis

Each layer adds one filter. The study reports L5 as the headline count and L4 as the denominator for "translation".

| Layer | Filter added | Neuro-oncology per year (2000 → 2025) |
|---|---|---|
| L0 | any MeSH heading (≈ v1 scope, MeSH part only) | 3,434 → 7,938 |
| L1 | MeSH **Major Topic** | 2,786 → 7,582 |
| L2 | + Humans | 2,576 → 7,456 |
| L3 | + primary research only (no reviews, case reports, letters, editorials, guidelines, protocols, errata, retracted…) | 1,349 → 5,515 |
| L4 | + English → **denominator: primary research output** | 1,231 → 5,465 |
| **L5** | + `"Clinical Trial"[pt]` → **primary outcome: clinical-trial publications** | **128 → 156 (range 106–220)** |

**L5 puts neuro-oncology in the hundreds (106–220, mean 175 per year), which matches your mentor's expectation.**
(v1 already had a trial column in this range: its `Total_Trials` for neuro-oncology was 183 / 264 / 241 / 180 in 2000 / 2010 / 2020 / 2024.
The 5,000–20,000 figures were v1's `Count` column, i.e., all literature. L5 is lower than v1's `Total_Trials` because it also requires
Major Topic, humans, English and a primary publication type, and it counts each record in one year only.) It is also the right
unit for a study about *translation*: it counts publications reporting clinical trials, not the whole brain-tumour literature.
Please confirm with your mentor that "publication counts in the 100s" meant clinical-trial publications. If they instead
meant "clinical research" (trials + observational), there is no stable MeSH filter for that: `Observational Study[pt]`
only exists from 2014, so it would create a fake surge in 2014.

### 3.3 Search strings: rules and exact terms

Full strings, MeSH unique IDs, tree numbers and every exclusion with its rationale are in **`search_strategy_v2.md`**.
The rules:

1. **MeSH only, Major Topic, for all five**: same field, same tags, same filters for every subspecialty and the denominator.
2. **Audited tree.** For each parent heading every descendant was listed with its trial count, and descendants owned by
   another specialty were excluded a priori (e.g., Fibromyalgia 1,039 trial records; Diabetic Foot 812; Pituitary
   Neoplasms 295; Fabry disease 125; Poliomyelitis, mostly vaccine trials, 170).
3. **Exclusion by positive enumeration**, not `NOT`. v1's `NOT "myocardial infarction"[tiab]` deleted every stroke trial
   that mentioned MI in its abstract (e.g., antiplatelet trials with a stroke/MI/death composite). v1's `NOT psychogenic[tiab]`
   deleted epilepsy papers that discuss PNES, and `NOT "bowel movement"[tiab]` deleted Parkinson constipation papers. v2 never
   uses free-text NOTs. It searches the parent as `[majr:noexp]` and lists every retained child.
4. **Machine-checked.** Every query must come back from PubMed with no ignored or unrecognised terms, otherwise the notebook
   stops. (This check catches the bug that broke Neurocritical Care and Neuroimmunology in v1. It also caught two invalid
   publication-type names in my own first draft.)

---

## 4. Step by step: how do we know the extraction method and search terms are right?

This is the central validity question of the study. The reasoning, in order:

1. **Define the construct in words before writing any syntax.** "A neuro-oncology clinical-trial publication is a
   report of a prospective interventional study in humans in which a primary or metastatic CNS tumour is a central subject."
   Write the same sentence for each comparator. Every later step is checked against these sentences.
2. **Map the words to a controlled vocabulary.** MeSH is assigned by NLM from the full record, so it is the same across
   decades and specialties in a way that author wording is not. Choose descriptors from the MeSH tree (record the unique ID and tree number) and
   search them as Major Topic so the disease is central.
3. **Audit each branch descendant by descendant.** Explosion silently pulls in everything below a heading. List the
   descendants, count what each contributes, and exclude the ones that fail the step-1 sentence (this is how fibromyalgia, diabetic foot,
   Fabry disease and pituitary adenoma were found). Write the exclusions down *before* looking at trends.
4. **Verify the syntax mechanically.** PubMed silently drops terms it does not recognise. Check `querytranslation` and the
   warning list for every query and refuse to run if anything was ignored. Always parenthesise; PubMed evaluates Boolean operators left to right.
5. **Make every arm symmetric.** Same fields, tags and filters for all subspecialties *and* for the denominator. No free text for one arm only.
6. **Check stability over time.** For every heading and publication type, check the year it was introduced (the
   notebook does this automatically: e.g., "Brain Injuries, Traumatic" only exists since 2017, and `Observational Study[pt]` since 2014).
   Then account for NLM's indexing regime changes: fully automated indexing from April 2022, and the MTIX neural indexer in 2024, which
   applies ~50% more terms ([NLM](https://www.nlm.nih.gov/pubs/techbull/ma24/ma24_mtix.html)). The defence is to analyse **shares and ratios
   whose numerator and denominator come from the same indexing system**, plus sensitivity analyses restricted to 2000–2021.
7. **Measure precision (PPV)** on a stratified random sample: 60 records per subspecialty, half from 2000–2012 and half from 2013–2025
   so drift would show. Two blinded reviewers, κ, adjudication, Wilson 95% CI. The notebook exports the sample and computes PPV once it is filled in.
   *Expect PPV for "this is a primary trial report" to be well below 100%.* NLM also assigns `Clinical Trial` to secondary
   and post-hoc analyses of trials; in a 2020 neuro-oncology test batch many such papers appeared. Decide with your mentor whether
   those count as "translation output" (defensible) or need manual exclusion via the spreadsheet's `include_final` column.
8. **Measure recall** against an external reference set: PMIDs that ClinicalTrials.gov links to interventional trials
   for each condition. The notebook reports concept recall (does the MeSH definition find them?) and pipeline recall (does L5 find them?).
9. **Run sensitivity analyses on every judgement call** and report whether the conclusion changes. The notebook runs four: exclude
   2020–21 (COVID surge), exclude 2025, 2000–2021 only (before automated indexing), and the v1 year filter; all four agree (§6d).
   Two more worth adding before submission: neuro-oncology with pituitary tumours, and Neuromuscular without its exclusions.
10. **Freeze and log.** Save the PMID lists, query strings, PubMed translations and the extraction date (the notebook writes
    `query_log_<date>.csv` and caches every response). PubMed changes daily, so the frozen record-level dataset is the thing that makes the study reproducible.

---

## 5. The spreadsheet: how to organise it

The notebook already builds a **draft** workbook (`v2_outputs/NeuroTrials_2000_2025_DRAFT_v2.xlsx`) from the v2 L5 set, so you can see the design with real rows. Treat its content as provisional until the search terms are signed off.

**Design principle:** one master table, one row per publication; everything else is derived from it.

| Question you asked | Recommendation | Why |
|---|---|---|
| Tabs per subspecialty? | **No as the primary store.** Use one master sheet with five TRUE/FALSE subspecialty columns. Per-subspecialty tabs exist only as generated, read-only filtered copies. | 797 of the 31,594 trial publications (2.5%) belong to two or more of the five, mostly Movement–Dementia (412: Parkinson disease dementia, Lewy body, Huntington disease) and Stroke–Dementia (252: vascular dementia). Neuro-oncology overlaps little (largest: 27 with stroke). Separate tabs would duplicate those rows, and edits made in one copy would not reach the other. |
| Tabs per year? | **No.** Year is a column. | 26 tabs cannot be filtered, pivoted or analysed together. |
| Rows? | One PubMed record (PMID). | A PMID is unique and stable, and it links to PubMed, CT.gov (via NCT) and DOIs. |
| Columns? | PMID · year (issue year) · title · journal · **phase** · phase_source · phase_confidence · randomized · publication types · NCT IDs · 5 subspecialty flags · n_subspecialties · major MeSH · language · DOI · PubMed link · manual: `study_design` · **`include_final`** · `exclusion_reason` · `reviewer_notes` | Everything needed to filter, audit and re-count. |
| Type of study? | A column, not a tab: publication types as NLM assigned them, plus `randomized`, plus a manual `study_design` column (primary trial report / secondary analysis / long-term follow-up / pooled analysis). | Answers the PPV question in §4 step 7. |
| Specify the phase? | Yes, one mutually exclusive category per record: 0, I, I/II, II, II/III, III, IV, *Not stated*, with `phase_source` (publication type / title / abstract) and `phase_confidence`. | v1 counted the same record in several phases, and also counted reviews that merely mentioned "phase III". Many surgical, device, rehabilitation and behavioural trials legitimately have no phase, so "Not stated" must be its own category. |
| Exclude abstracts? | (a) **Conference abstracts:** yes. They are essentially absent from MEDLINE, and the L3 filter removes the rest. (b) **Abstract text column:** keep it out of the master (it makes rows unreadable); include it only in the Validation_Sample sheet, where reviewers need it. | |

Sheets: `README` · `Search_Strategy` (every query, exact) · `Exclusion_Registry` · **`All_Trial_Publications` (master; edit only here)**
· one filtered copy per subspecialty · `Annual_Counts_by_Phase` · `Annual_Counts_by_Layer` · `Overlap_Matrix` · `Validation_Sample`.

---

## 6. How well do the statistical analyses hold up?

**Short answer: they do not support the title as written.** Two of v1's own analyses contradict "fastest":
the CAGR table ranks neuro-oncology **4th of 10**, and the final negative-binomial model (cell 21) gives IRR 1.014,
**p = 0.60**, i.e., no evidence that neuro-oncology grew faster than the rest of neurology. The analyses that look favourable
(momentum shift, 2003 inflection) are the least reliable ones.

| v1 analysis | Problem | Consequence | v2 replacement |
|---|---|---|---|
| Linear regression of raw counts (cells 8–9); "significance rank" by p-value | Slope in papers/yr scales with field size. Raw counts grow with PubMed itself (R² ≈ 0.9 for everything). Autocorrelated residuals make p-values far too small. **A p-value is not an effect size and cannot rank anything.** | Stroke "fastest" by slope only because it is biggest; the ranking by p is meaningless | NB regression with offset → **APC (%/yr) with 95% CI** |
| Piecewise regression, 1 forced breakpoint (pwlf; cells 9, 11, 12) | Always finds a break (no test of break vs no break). Unseeded optimiser (results can change between runs). No minimum segment length. Raw counts. | Neuro-oncology's "2003 inflection" is a slope estimated from **4 points** | Segmented NB on log scale (NCI Joinpoint logic), 0–2 joinpoints chosen by BIC, ≥ 4 yrs per segment, bootstrap CI |
| "Momentum shift" (slope 2 − slope 1) and "Future prediction: Accelerating" | Absolute papers/yr, scale-dependent; breaks near 2021 coincide with the 2022 automated-indexing switch and the COVID publishing surge; extrapolation is not prediction | Stroke/neuromuscular "−1,264 / −848 papers per year" coincide with the indexing switch and the post-COVID drop, so they cannot be read as real slowdowns; neuro-oncology's apparent lead partly reflects its free-text terms | Drop "prediction" language. Report segment APCs of the **share** series plus sensitivity analyses excluding 2020–21 and ≥2022 |
| Bar labels `f'+{width:.1f}'` | Prints "+-1264.1" for negative values | Visible error in a figure | Fixed |
| CAGR from endpoints 2000 and 2025 (cells 17, 21) | Uses 2 of 26 points; sensitive to a noisy or incomplete end year; Neurocritical Care 7 → 442 gives an 18% "CAGR" that comes from the broken query | Unstable ranking | Regression-based APC / AAPC over all years |
| NB with interactions (cell 19) | **Did not converge** (ConvergenceWarning), so its estimates are not valid. Stroke as reference only answers "vs stroke". | p = 2e-20 for neuro-oncology here vs p = 0.60 in cell 21. Same data, opposite conclusions, which shows how fragile it is | Converged NB, dispersion estimated, cluster-robust SEs, neuro-oncology as reference, FDR |
| GLM NB (cell 21) | `alpha` fixed at 1.0 (statsmodels warning), not estimated | SEs/CIs wrong | Dispersion estimated by ML |
| KneeLocator "inflection" (cell 19) | A heuristic for elbow detection, not a statistical test; returned 2024 (the second-to-last point) | Endpoint artefact | Removed |
| Phase 100% stacked areas (cell 15) | Proportions of 0–3 trials per year; 0/0 drawn as blank | Item 7 | Counts by 5-year period with *n* printed |
| "Translation" never measured | Title claims fastest *translating*; no analysis models trials relative to research output | Claim untested | **Translational intensity** = trial publications per primary article, modelled with NB (offset = own L4) |

### v2 results (from the executed notebook)

**Unit:** L5 clinical-trial publications, one publication year per record, 2000–2025. Models: negative binomial (NB2, dispersion
estimated) of yearly counts on calendar year, with a log offset that defines the metric. APC = annual percent change, 95% CI from
HAC (Newey–West) standard errors because yearly residuals are autocorrelated.

**(a) Growth by subspecialty, APC %/yr (95% CI)**

| Subspecialty | Share of all neurology trial publications | Translational intensity (trial pubs per primary article) | Share of all neurology primary research | Absolute trial publications |
|---|---:|---:|---:|---:|
| **Neuro-oncology** | -1.37 (-2.10 to -0.62) | -5.96 (-7.21 to -4.68) | 1.03 (0.76 to 1.31) | 0.37 (-1.21 to 1.97) |
| Vascular/Stroke | 1.54 (0.99 to 2.08) | -3.27 (-3.65 to -2.90) | 1.15 (0.92 to 1.38) | 3.31 (2.65 to 3.97) |
| Cognitive/Dementia | -0.42 (-1.30 to 0.46) | -4.85 (-5.66 to -4.03) | 0.88 (0.24 to 1.53) | 1.32 (0.62 to 2.02) |
| Movement Disorders | -1.56 (-1.98 to -1.15) | -5.20 (-6.06 to -4.34) | 0.07 (-0.13 to 0.28) | 0.17 (-0.81 to 1.16) |
| Neuromuscular | 0.06 (-0.79 to 0.91) | -3.00 (-3.77 to -2.22) | -0.57 (-0.97 to -0.17) | 1.78 (1.22 to 2.34) |

How to read the four columns:
* *Share of all neurology trial publications* (offset: all-neurology L5) is the closest single measure of "is this field's trial output
  growing faster than neurology's?". **Neuro-oncology's share fell 1.37%/yr (95% CI 0.62 to 2.10).** Stroke is the only field whose share grew.
* *Translational intensity* (offset: the field's own L4 primary research) asks "for every primary research article, how many trial
  publications?". It falls in every field, and in all neurology too (12.4 → 6.2 trial publications per 100 primary articles, 2000 → 2025),
  partly because NLM assigns `Clinical Trial` less often than it used to. Read it **comparatively**: neuro-oncology's fell fastest
  (10.4 → 2.9 per 100).
* *Share of neurology primary research* (offset: all-neurology L4): neuro-oncology's **research** output share grew by +1.03%/yr (95% CI 0.76 to 1.31),
  second only to stroke. Neuro-oncology research grew, but its trial output did not keep pace.
* *Absolute*: neuro-oncology trial publications were flat at +0.37%/yr (95% CI -1.21 to 1.97), about 106–220 a year throughout.

**(b) Each comparator vs neuro-oncology** (pooled NB with year × subspecialty interaction, cluster-robust SE by year, Benjamini–Hochberg FDR).
Positive = the comparator grew faster than neuro-oncology:

| Outcome | Comparator | Comparator's yearly growth relative to neuro-oncology (95% CI) | p (FDR) |
|---|---|---:|---|
| Share of neurology trials | Vascular/Stroke | +2.9%/yr (+1.9 to +3.9) | <0.001 |
| Share of neurology trials | Cognitive/Dementia | +1.0%/yr (-0.3 to +2.3) | 0.186 |
| Share of neurology trials | Movement Disorders | -0.2%/yr (-1.0 to +0.6) | 0.621 |
| Share of neurology trials | Neuromuscular | +1.4%/yr (+0.2 to +2.7) | 0.045 |
| Translational intensity | Vascular/Stroke | +2.9%/yr (+1.7 to +4.0) | <0.001 |
| Translational intensity | Cognitive/Dementia | +1.2%/yr (+0.1 to +2.3) | 0.043 |
| Translational intensity | Movement Disorders | +0.8%/yr (-0.1 to +1.7) | 0.071 |
| Translational intensity | Neuromuscular | +3.1%/yr (+2.0 to +4.3) | <0.001 |

No comparator grew significantly *slower* than neuro-oncology on either outcome.

**(c) Joinpoint (the "inflection point" question)**, share-of-neurology-trials series, 0–2 joinpoints chosen by BIC, ≥ 4 years per segment:

| Subspecialty | Joinpoints (BIC) | 95% CI (bootstrap, 1-joinpoint model) | Segment APCs (%/yr) | AAPC 2000–2025 |
|---|---|---:|---|---:|
| Neuro-oncology | [2005] | (2003, 2016) | [4.41, -2.01] | -0.76 |
| Vascular/Stroke | none | – | [1.54] | 1.54 |
| Cognitive/Dementia | [2013] | (2003, 2020) | [-2.5, 1.88] | -0.42 |
| Movement Disorders | [2006, 2013] | – | [1.6, -4.46, -0.16] | -0.97 |
| Neuromuscular | [2015] | (2008, 2021) | [-1.71, 3.1] | 0.19 |

Neuro-oncology's only joinpoint is a **peak** around 2005 (wide CI), after which its share declines. There is no evidence of an
acceleration in the 2000s; v1's "2003 inflection" was a slope fitted to 4 points of a raw-count series that included all literature.

**(d) Sensitivity analyses** (APC of share of neurology trials, %/yr):

| Subspecialty | Main (2000-2025) | Excl. 2020-2021 | 2000-2021 only | Excl. 2025 | v1 year filter (pdat) |
|---|---:|---:|---:|---:|---:|
| Neuro-oncology | -1.37 | -1.41 | -1.01 | -1.20 | -1.70 |
| Vascular/Stroke | +1.54 | +1.58 | +1.47 | +1.63 | +1.54 |
| Cognitive/Dementia | -0.42 | -0.39 | -1.24 | -0.64 | -0.48 |
| Movement Disorders | -1.56 | -1.56 | -1.85 | -1.63 | -1.68 |
| Neuromuscular | +0.06 | 0.00 | -0.57 | -0.17 | +0.11 |

Neuro-oncology is negative in every variant (-1.70 to -1.01); stroke positive in every variant (1.47 to 1.63).
The conclusion does not depend on COVID years, the incomplete 2025 indexing, the post-2022 automated indexing, or the year-assignment rule.

**(e) What *is* distinctive about neuro-oncology: phase mix and design**

| Subspecialty | No phase stated 2000–12 | No phase stated 2013–25 | Randomised 2000–12 | Randomised 2013–25 | III or II/III among labelled 2000–12 | III or II/III among labelled 2013–25 | Early phase (0, I, I/II) among labelled, 2000–25 (95% CI) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Neuro-oncology | 55% | 41% | 18% | 33% | 12% | 18% | 33.9 (32.0–35.9) |
| Vascular/Stroke | 95% | 91% | 49% | 78% | 32% | 44% | 14.0 (12.0–16.4) |
| Cognitive/Dementia | 95% | 85% | 55% | 81% | 25% | 34% | 23.7 (20.3–27.4) |
| Movement Disorders | 97% | 84% | 41% | 75% | 28% | 37% | 24.3 (20.6–28.3) |
| Neuromuscular | 93% | 75% | 48% | 71% | 35% | 42% | 20.1 (17.4–23.0) |

Neuro-oncology has the most early-phase portfolio of the five (about a third of phase-labelled trial publications are phase 0/I/I-II,
vs 14–24% elsewhere), it states a phase far more often, and its trials are far less often randomised (single-arm phase II is the
norm in oncology). Stroke's portfolio moved the opposite way, towards phase III. These are robust, descriptive, publishable findings.
Caveat: outside oncology, most trial publications state no phase (device, surgical, rehabilitation and behavioural trials have none),
so the phase columns describe the *labelled* subset only.

**(f) Recall against ClinicalTrials.gov** (relative recall: MEDLINE PMIDs that CT.gov links as results of interventional trials for each condition; the registry is queried live, so the reference set grows slightly between runs):

| Subspecialty | Reference PMIDs (MEDLINE) | Concept recall %, Major Topic (L1) | Concept recall %, any heading (L0) | L1 recall %, 2000–12 | L1 recall %, 2013–25 | …of which typed Clinical Trial | Pipeline recall % (L5) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Neuro-oncology | 1,736 | 73.2 | 74.8 | 75.2 | 72.4 | 1,061 | 78.6 |
| Vascular/Stroke | 6,230 | 60.1 | 69.0 | 47.6 | 63.3 | 3,629 | 61.0 |
| Cognitive/Dementia | 2,518 | 57.6 | 59.8 | 56.3 | 57.8 | 1,401 | 59.8 |
| Movement Disorders | 1,893 | 64.8 | 66.0 | 73.7 | 62.3 | 1,009 | 64.7 |
| Neuromuscular | 2,353 | 47.4 | 48.7 | 33.9 | 52.0 | 1,251 | 55.6 |

* Recall is moderate everywhere. Part of the gap is the reference set: CT.gov conditions are broad (an atrial-fibrillation trial
  lists "stroke"; a diabetes trial lists "neuropathy"), so its PMIDs include papers where the subspecialty is not a central topic.
  The any-heading column shows how much of the gap is the Major Topic requirement (the precision/recall trade-off).
* **Neuro-oncology has the highest recall of the five** (73% vs 47–65%). If anything,
  the pipeline under-counts the comparators more than neuro-oncology, so the finding that neuro-oncology's trial share falls is conservative.
* **Drift check (period columns).** Neuro-oncology's recall is stable (75% → 72%), so its declining trial share is
  not a retrieval artefact. Recall *rose* for Stroke (48% → 63%) and Neuromuscular (34% → 52%),
  and fell for Movement Disorders (74% → 62%). Part of Stroke's rising share, and of Neuromuscular's post-2015 upturn,
  may therefore reflect better capture of recent trials rather than more trials. The early-period reference sets are small (trial
  registration only became standard after 2005), so state this as a limitation; it does not change the neuro-oncology result.

**(g) Not yet done (needs people, not code)**
1. **Precision (PPV).** `v2_outputs/validation_sample_to_review.csv` holds 300 records (60 per subspecialty, half from each period).
   Two reviewers independently answer four Y/N questions per record (subspecialty is a central topic? a clinical trial? the *primary* report
   of that trial? phase correct?), a third person settles disagreements, and the notebook then computes PPV (Wilson 95% CI) per subspecialty
   and per period, plus Cohen's κ. Budget about 2–3 hours per reviewer.
2. **Secondary analyses.** NLM tags post-hoc, pooled and long-term follow-up analyses of trials as `Clinical Trial`. In a 200-record test batch of
   2020 neuro-oncology L5 records many were secondary. Decide with your mentor whether they count as translation output; if not, the
   `study_design` / `include_final` columns in the workbook are where they get excluded.

**(h) Title.** "Fastest translating" is not supported by any metric above, and two of v1's own analyses already disagreed with it (CAGR rank 4/10; cell 21 p = 0.60).
Titles the data do support, for example:
* *Early-phase dominance of neuro-oncology clinical trials compared with four major neurology subspecialties: a bibliometric analysis, 2000–2025.*
  (This lines up with your other draft, `AAN_Abstract_Comparative_Publication_Trends_and_Early_Phase_Clinical_Trial_Output…`.)
* *Neuro-oncology research output grew faster than its clinical-trial output, 2000–2025: a comparative bibliometric analysis of five neurology subspecialties.*

---

## 7. Neurocritical Care: why the phase chart has years with zero trials

**Root cause: a query bug, made worse by the plot.**

1. v1's string contains `"Intensive Care"[MeSH]`. **That is not a MeSH descriptor.** The descriptors are *Critical Care*
   (D003422) and *Intensive Care Units* (D007362). PubMed answered with `quotedphrasesnotfound: "Intensive Care"[MeSH]` and
   silently dropped the entire `(("Brain Injuries, Traumatic"[MeSH] OR "Coma"[MeSH]) AND "Intensive Care"[MeSH])` branch.
   **v1's Neurocritical Care was therefore just the literal phrase `"Neurocritical care"[tiab]`.** Live check: the v1
   string and the phrase alone give the same count in 15 of 26 years (e.g., 2000: 7 vs 7; 2010: 48 vs 48) and within a few records in the rest (2025: 443 vs 447; the small gap is v1's `NOT "neonatal intensive care"[tiab]`).
2. That phrase took off after the Neurocritical Care Society (2002) and its journal (2004). So the 7 → 442 "growth",
   the 18% CAGR and the IRR of 1.12 (p ≈ 10⁻¹⁹⁷) measure **vocabulary adoption, not research growth**.
3. Most papers using the phrase are reviews, editorials and society papers, so the phase-filtered counts are 0 in most years.
   Re-running v1's three phase filters for Neurocritical Care today: in **14 of 26 years all three are 0** (a blank gap in the 100% plot), and in 1 more year exactly one record matched (a 100% bar of one colour):

| Year | v1 'Count' | Phase I | Phase II | Phase III | Total_Trials | v2 corrected NCC, L5 |
|---|---:|---:|---:|---:|---:|---:|
| 2000 | 7 | 0 | 0 | 0 | 0 | 3 |
| 2001 | 7 | 0 | 0 | 0 | 1 | 10 |
| 2002 | 5 | 0 | 0 | 0 | 0 | 4 |
| 2003 | 6 | 0 | 0 | 0 | 0 | 7 |
| 2004 | 18 | 0 | 0 | 0 | 2 | 15 |
| 2005 | 22 | 0 | 0 | 0 | 2 | 13 |
| 2006 | 17 | 0 | 0 | 0 | 1 | 10 |
| 2007 | 34 | 0 | 0 | 0 | 2 | 8 |
| 2008 | 39 | 0 | 0 | 0 | 1 | 14 |
| 2009 | 39 | 0 | 0 | 0 | 2 | 15 |
| 2010 | 48 | 0 | 0 | 0 | 2 | 11 |
| 2011 | 55 | 0 | 0 | 0 | 3 | 20 |
| 2012 | 88 | 1 | 1 | 1 | 4 | 6 |
| 2013 | 97 | 1 | 2 | 0 | 1 | 10 |
| 2014 | 119 | 0 | 0 | 1 | 5 | 18 |
| 2015 | 148 | 0 | 0 | 0 | 3 | 4 |
| 2016 | 166 | 0 | 0 | 0 | 1 | 7 |
| 2017 | 185 | 0 | 1 | 1 | 3 | 13 |
| 2018 | 194 | 2 | 2 | 1 | 3 | 6 |
| 2019 | 184 | 2 | 3 | 1 | 3 | 12 |
| 2020 | 230 | 1 | 1 | 0 | 2 | 4 |
| 2021 | 270 | 0 | 2 | 1 | 6 | 10 |
| 2022 | 303 | 3 | 4 | 2 | 5 | 10 |
| 2023 | 287 | 5 | 7 | 3 | 3 | 6 |
| 2024 | 307 | 2 | 3 | 0 | 5 | 9 |
| 2025 | 443 | 1 | 3 | 1 | 7 | 8 |

The right-hand column is the corrected definition (L5): 3–20 trial publications a year, mean 10.
4. The 100% stacked plot divides by (Phase I + II + III + 1e-9). In a year where all three are 0, every share is 0 and
   the area is blank; in a year with a single trial, one phase is 100%. The gaps are an artefact of dividing tiny counts.
5. `get_pubmed_count()` returned 0 on any network error, so some zeros could be failed requests, not real counts.
6. A second invalid term exists elsewhere: Neuroimmunology's `"Systemic Lupus Erythematosus"[MeSH:NoExp]` (the
   descriptor is *Lupus Erythematosus, Systemic*). Its NOT clause was silently ignored.

**Fix.** v2 refuses to run any query with an unrecognised term. Neurocritical care, defined properly (acute brain-injury
condition as major topic AND Critical Care / ICU / Critical Illness MeSH), gives about **10 trial publications per year**.
That is real but too sparse for year-by-year phase proportions, and it is not a top-5 subspecialty (§2). If your mentor
wants it kept, report it in 5-year periods as a descriptive appendix, not in the statistical comparison.

---

## 8. Final gloss-over: other errors and road bumps

Cell numbers refer to the v1 notebook (0-indexed, as Colab shows them). **Fixed in v2** means the revised notebook no longer has the problem.

### A. Data extraction (these change the numbers)

| # | Issue | Effect | Status |
|---|---|---|---|
| A1 | `get_pubmed_count()` (cell 3) catches every exception and **returns 0**. | A timeout or HTTP 429 becomes a real-looking zero. Without a log you cannot tell failed requests from true zeros. | Fixed: retries with back-off, then **stops** instead of returning 0 |
| A2 | `Entrez.email = "your.email@example.com"`, no API key, fixed 0.35 s sleep. | NCBI can throttle or block placeholder emails; the ~1,300 v1 queries ran right at the 3 requests/s limit, which makes A1 likely. | Fixed: email/key read from environment; rate limiter; all responses cached |
| A3 | `datetype="pdat"` with `mindate=maxdate=year` matches **either** the electronic or the print date. | ~11% of all records, ~17% of trial records, counted in two consecutive years. Inflates every count and smears trends by a year. | Fixed: each record counted once, in its issue year |
| A4 | Two invalid terms silently dropped by PubMed: `"Intensive Care"[MeSH]` (Neurocritical Care) and `"Systemic Lupus Erythematosus"[MeSH:NoExp]` (Neuroimmunology; correct descriptor *Lupus Erythematosus, Systemic*). | Neurocritical care became one free-text phrase (§7); Neuroimmunology's exclusion never applied. | Fixed: any query with an unrecognised term stops the notebook |
| A5 | Free-text `[tiab]` terms for neuro-oncology only. | Adds ~4,300 records/yr in 2020 that no other arm could retrieve, including non-MEDLINE and in-vitro papers; biases the comparison in neuro-oncology's favour as PubMed's non-MEDLINE share grew from 9% to 42%. | Fixed: MeSH-only for all arms |
| A6 | Free-text `NOT`s delete real studies. Records removed 2000–2025: Stroke `NOT "myocardial infarction"[tiab]` **12,412** (1,458 clinical trials); Epilepsy `NOT psychogenic/non-epileptic` 2,543; Movement `NOT "bowel movement" / Eye Movements` 598; Sleep `NOT Anesthesia[MeSH]` 680. | Undercounts stroke trials in particular (stroke/MI composite outcomes are standard in antiplatelet and cardiovascular trials). | Fixed: no free-text `NOT`s; positive enumeration of MeSH children |
| A7 | Denominator `"Neurology"[MeSH] OR "Nervous System Diseases"[MeSH]` is **not a superset** of the numerators: neuro-oncology's free-text `[tiab]` hits are outside it. | "Share of neurology" can be biased and is not bounded by 100%. | Fixed: denominator built with the same layer filters (`Nervous System Diseases[majr]`, L4 or L5) |
| A8 | Phase filters overlap and match non-trials. Across v1's ten subspecialties (2000–2025), the v1 Phase III filter matched 7,814 records; only 2,882 (37%) carry the *Clinical Trial, Phase III* publication type, and 2,325 (30%) are reviews/meta-analyses that merely mention "phase III". In 20 of 260 subspecialty-years, Phase I + II + III exceeds v1's own Total_Trials. | Phase totals are inflated; the same paper appears in several phases; reviews counted as trials. | Fixed: one mutually exclusive phase per record, from publication type → title → abstract, trials only |
| A9 | Overlapping subspecialties are **summed** in the all-subspecialty phase chart (cell 14): Huntington disease, vascular dementia and Parkinson disease dementia sit in two arms. | Double-counted bars. | Fixed: union de-duplicated; overlap reported (§5) |
| A10 | 2025 is not fully indexed (MeSH and publication types are added weeks to months after a record appears; ~182,000 PubMed records were still in-process when checked). | MeSH-based 2025 counts are low; endpoint CAGR (B4) is very sensitive to this. | v2: sensitivity analysis without 2025; re-extract before submission and state the date |
| A11 | Raw counts never saved with an extraction date, and the CSV written in cell 7 is not in the repository. | PubMed changes daily, so v1's figures cannot be reproduced. | Fixed: query log with date and PubMed translation, PMID-level master file, cache |

### B. Statistics

| # | Issue | Status |
|---|---|---|
| B1 | Ranking by **p-value** (cell 9) and slopes in papers/yr (cells 8–9). A p-value is not an effect size; slopes scale with field size; residuals are autocorrelated, so the p-values are far too small. | Replaced by NB APC (%/yr) with HAC CIs |
| B2 | `pwlf.fit(2)` always returns a break, is **unseeded** (differential evolution; results can change between runs), and has no minimum segment length. `random.seed(42)` in cell 3 seeds Python's `random` module, which nothing uses; it does not seed numpy or pwlf. | Replaced by BIC-selected segmented NB, ≥ 4 yrs/segment, seeded bootstrap |
| B3 | "Momentum shift" and "Future Prediction: Accelerating" (cells 9, 12): differences of raw slopes, extrapolated. | Removed; segment APCs of the share series instead |
| B4 | CAGR from two endpoints (cell 17). Uses 2 of 26 points; for Neurocritical Care 7 → 442 produces an "18% CAGR" from the broken query. | Replaced by regression APC/AAPC over all years |
| B5 | NB with interactions (cell 19) **did not converge** (ConvergenceWarning in the saved output); estimates are invalid. | Fixed: converged fits only (the notebook stops otherwise) |
| B6 | GLM NB (cell 21) with `alpha` fixed at 1.0 (ValueWarning in the saved output). | Fixed: dispersion estimated |
| B7 | Cells 19 and 21 reach **opposite conclusions** from the same data (p = 2 × 10⁻²⁰ vs p = 0.60). | Resolved by B5/B6 and a single pre-specified model |
| B8 | KneeLocator "inflection" (cell 19) is an elbow heuristic, not a test; it returned 2024, the second-to-last point. | Removed |
| B9 | `Trial_Intensity_Ratio` (trials per publication) is computed in cell 17 but never analysed, although it is the closest thing in v1 to "translation". | Now a primary outcome (translational intensity) |
| B10 | Cell 21 compares neuro-oncology with the nine other fields pooled into one group that shares a single intercept, although their sizes differ 100-fold (Neurocritical Care tens of papers, Stroke tens of thousands) and the pool includes the broken Neurocritical Care series. With dispersion also fixed at 1 (B6), its p-value cannot be interpreted. | Each subspecialty has its own intercept; contrasts are pairwise with FDR |

### C. Figures and code

| # | Issue | Status |
|---|---|---|
| C1 | Bar labels `f'+{width:.1f}'` (cell 12, line 80) print "+-1264.1" for negative values. | Fixed |
| C2 | 100% stacked areas of 0–3 trials per year (cell 15); 0/(0 + 1e-9) draws as a blank gap (§7). | Replaced by counts per 5-year period with *n* printed |
| C3 | Cell 15 overwrites `subspecialties` (the query dictionary from cell 3) with an array of names. Re-running cell 7 afterwards crashes (`.items()` on an array), and any later re-extraction is silently impossible. | Fixed: distinct names |
| C4 | Cell 20 checks `'inflection_year' in locals()`, so the figure depends on whether cell 19 happened to run first (hidden notebook state). | Removed |
| C5 | Seaborn FutureWarning (`palette` without `hue`, cell 12) in the saved outputs. | Fixed |
| C6 | Comments and printed text overclaim: "The Alchemy of Slopes" (cell 8), "Future Prediction" (cell 9), "masterwork", "Forging" (cell 11), "Conclusion: Empirical proof established" (cell 21). A reviewer or mentor reading the notebook will notice. | Neutral wording throughout |

### D. Repository hygiene

| # | Issue | Suggestion |
|---|---|---|
| D1 | Six notebooks with overlapping analyses and different titles in the repo root. | Keep one analysis notebook per abstract; archive the rest in a folder |
| D2 | Extensionless files `Oct 3`, `Oct 3 (excl white`, `Sep 21 (2)`, `Sep 21 (3)`. | Rename with extensions and a description, or remove |
| D3 | File name typo `PubMedLiterature`, plus commas, spaces and an en dash in file names. These break shell commands, LaTeX and some upload tools. | Use short ASCII names (e.g., `neuro_onc_translation_v2.ipynb`) |
| D4 | No `requirements.txt`; package versions not recorded. | The v2 notebook prints versions; pin them before submission |


---

## Files in this folder

| File | What it is |
|---|---|
| `AAN_NeuroOnc_Translation_v2.ipynb` | Revised, executed notebook (runs in Colab; set `NCBI_EMAIL`) |
| `notebook_source.py`, `build_notebook.py` | Source the notebook is built from |
| `search_strategy_v2.md` | Exact search strings, MeSH IDs and tree numbers, exclusion registry with rationale |
| `data/search_terms_v2.json` | The frozen term lists |
| `data/v1_rerun_counts.csv` | v1's 10 queries re-run today (for before/after comparison) |
| `v2_outputs/` | All tables, figures, the flow diagram, the draft workbook and the validation sample produced by the notebook |

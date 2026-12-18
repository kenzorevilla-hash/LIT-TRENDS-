# %% [markdown]
# This script uses Graphviz's orthogonal splines and hidden "point" nodes to recreate the classic 90-degree branching arrows of a standard PRISMA flow diagram. It is designed to run directly in a Google Colab cell and will render the diagram inline.
#
# The `counts` dictionary is filled automatically from the PubMed pipeline below, so every box is a computed number. The diagram is drawn in the **PRISMA Flow Diagram** section, right after the data extraction.

# %%
import graphviz
from IPython.display import display


def generate_prisma_flow(counts):
    # Initialize the directed graph with orthogonal lines for a clean, structural look
    dot = graphviz.Digraph(name="PRISMA_Bibliometric", format="png")
    dot.attr(rankdir='TB', splines='ortho', nodesep='0.4', ranksep='0.35')

    # Global node settings (professional PRISMA styling)
    dot.attr('node', shape='box', style='filled', fillcolor='#f8f9fa',
             fontname='Arial', fontsize='11', margin='0.2,0.1')
    dot.attr('edge', fontname='Arial', fontsize='10')

    # One screening step: a hidden point node creates the 90-degree exclusion branch
    def screening_step(prev, step, kept_label, excl_label, kept_color='#f8f9fa', excl_color='#ffebee'):
        dot.node(f'p_{step}', shape='point', width='0', height='0')
        dot.node(f'x_{step}', excl_label, fillcolor=excl_color)
        dot.node(step, kept_label, fillcolor=kept_color)
        dot.edge(prev, f'p_{step}', dir='none')
        dot.edge(f'p_{step}', step)
        dot.edge(f'p_{step}', f'x_{step}')
        with dot.subgraph() as s:
            s.attr(rank='same')
            s.node(f'p_{step}')
            s.node(f'x_{step}')

    # ==========================================
    # 1. IDENTIFICATION PHASE
    # ==========================================
    dot.node('ident',
             f"Identification\n"
             f"MEDLINE records, {counts['years']}, with any MeSH heading\n"
             f"from the 5 subspecialty branches (n = {counts['identified']})")

    # ==========================================
    # 2. SCREENING: MeSH MAJOR TOPIC
    # ==========================================
    screening_step('ident', 'major',
                   f"Records remaining (n = {counts['after_major']})",
                   f"Excluded: Heading not a MeSH Major Topic\n(n = {counts['excl_major']})")

    # ==========================================
    # 3. SCREENING: HUMAN RESEARCH
    # ==========================================
    screening_step('major', 'humans',
                   f"Records remaining (n = {counts['after_humans']})",
                   f"Excluded: Not human research\n(n = {counts['excl_humans']})")

    # ==========================================
    # 4. SCREENING: PUBLICATION TYPE
    # ==========================================
    screening_step('humans', 'pubtype',
                   f"Records remaining (n = {counts['after_pubtype']})",
                   f"Excluded: Non-primary publication type\n"
                   f"(review, case report, letter, comment, editorial,\n"
                   f"guideline, protocol, erratum, retracted, other)\n"
                   f"(n = {counts['excl_pubtype']})")

    # ==========================================
    # 5. SCREENING: LANGUAGE
    # ==========================================
    screening_step('pubtype', 'english',
                   f"Records remaining (n = {counts['after_english']})",
                   f"Excluded: Not English\n(n = {counts['excl_english']})")

    # ==========================================
    # 6. INCLUDED PHASE
    # ==========================================
    screening_step('english', 'included',
                   "Included: clinical-trial publications\n"
                   f"(unique n = {counts['final_trials']})\n"
                   + "\n".join(f"• {name}: {n}" for name, n in counts['per_subspecialty'].items())
                   + "\n(categories overlap; see overlap matrix)",
                   f"Primary research, not a clinical trial\n(kept as denominator, n = {counts['not_trial']})",
                   kept_color='#e8f5e9', excl_color='#fff8e1')

    # ==========================================
    # 7. VALIDATION (precision estimate, not an exclusion step)
    # ==========================================
    dot.node('validation', counts['validation'], fillcolor='#e3f2fd')
    dot.edge('included', 'validation', style='dashed')

    return dot

# %%
!pip install -q --root-user-action=ignore statsmodels seaborn openpyxl graphviz requests scipy patsy

# %%
import os, re, sys, json, time, sqlite3, hashlib
import datetime as dt
import xml.etree.ElementTree as ET
from itertools import combinations

import numpy as np
import pandas as pd
import requests
import patsy
import scipy
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint, proportions_ztest
from IPython.display import display

# Rationale for every change from v1: REVIEW_and_recommendations.md (same folder)

# NCBI requires an email address. Replace "" with your actual email (or set the NCBI_EMAIL environment variable).
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
# Optional: an NCBI API key raises the limit from 3 to 10 requests per second
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")

# Study window, output folder and extraction date
STUDY_START, STUDY_END = 2000, 2025
YEARS = list(range(STUDY_START, STUDY_END + 1))
OUT = "v2_outputs"
os.makedirs(OUT, exist_ok=True)
os.makedirs(".pubmed_cache", exist_ok=True)
# Date the PubMed data were pulled. Re-runs read the cache, so set EXTRACTION_DATE to the original pull date when re-running
EXTRACTION_DATE = os.environ.get("EXTRACTION_DATE", dt.date.today().isoformat())

# Figure style used throughout (neuro-oncology is highlighted in red)
sns.set_theme(style="whitegrid")
PALETTE = {"Neuro-oncology": "#b71c1c", "Vascular/Stroke": "#1f77b4", "Cognitive/Dementia": "#2ca02c",
           "Movement Disorders": "#9467bd", "Neuromuscular": "#ff7f0e"}
pd.set_option("display.width", 200)

print("Extraction date:", EXTRACTION_DATE)
print("python", sys.version.split()[0], "| numpy", np.__version__, "| pandas", pd.__version__,
      "| statsmodels", statsmodels.__version__, "| scipy", scipy.__version__,
      "| matplotlib", matplotlib.__version__, "| seaborn", sns.__version__)

# %%
# ==========================================
# PubMed E-utilities client
# ==========================================
# - Caches every request (SQLite) so the dataset can be frozen and re-analysed; re-runs are fast
# - Retries with exponential backoff and RAISES on failure (v1 returned 0, so a network error looked like real data)
# - check() stops the notebook if PubMed ignores any term in a query (this would have caught the v1 Neurocritical Care bug)
# A cold run makes about 4,000 requests (30-40 minutes without an API key)


class QueryError(RuntimeError):
    pass


class PubMed:
    BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

    def __init__(self, email="", api_key="", cache_path=".pubmed_cache/pubmed_v2.sqlite"):
        self.email, self.api_key = email, api_key
        self.delay = 0.11 if api_key else 0.36  # respect NCBI rate limits
        self._last = 0.0
        self.db = sqlite3.connect(cache_path)
        self.db.execute("create table if not exists c (k text primary key, v text)")
        self.db.execute("create table if not exists x (k text primary key, v text)")

    def _get(self, endpoint, params, table="c", as_json=True):
        key = hashlib.sha256((endpoint + json.dumps(params, sort_keys=True)).encode()).hexdigest()
        hit = self.db.execute(f"select v from {table} where k=?", (key,)).fetchone()
        if hit:
            return json.loads(hit[0]) if as_json else hit[0]
        data = dict(params, tool="neuro_trials_bibliometrics")
        if as_json:
            data["retmode"] = "json"
        if self.email:
            data["email"] = self.email
        if self.api_key:
            data["api_key"] = self.api_key
        err = None
        for attempt in range(7):
            wait = self.delay - (time.time() - self._last)
            if wait > 0:
                time.sleep(wait)
            try:
                self._last = time.time()
                r = requests.post(self.BASE + endpoint, data=data, timeout=120)
                r.raise_for_status()
                if as_json:
                    out = r.json()
                    if "esearchresult" in out and "ERROR" in out["esearchresult"]:
                        raise QueryError(out["esearchresult"]["ERROR"])
                    text = json.dumps(out)
                else:
                    out = text = r.text
                self.db.execute(f"insert or replace into {table} values (?,?)", (key, text))
                self.db.commit()
                return out
            except QueryError:
                raise
            except Exception as e:  # network / 429 / 5xx: back off and retry
                err = e
                time.sleep(2 ** attempt)
        raise RuntimeError(f"E-utilities request failed after retries: {err}")

    def esearch(self, term, retmax=0, year=None, mindate=None, maxdate=None, **extra):
        p = {"db": "pubmed", "term": term, "retmax": retmax}
        if year is not None:
            p.update({"mindate": str(year), "maxdate": str(year), "datetype": "pdat"})
        if mindate is not None:
            p.update({"mindate": str(mindate), "maxdate": str(maxdate), "datetype": "pdat"})
        p.update(extra)
        return self._get("esearch.fcgi", p)["esearchresult"]

    def check(self, term):
        r = self.esearch(term)
        warn = r.get("warninglist") or {}
        bad = (warn.get("quotedphrasesnotfound") or []) + (warn.get("phrasesignored") or [])
        if bad or r.get("errorlist"):
            raise QueryError(f"PubMed ignored part of the query: {bad or r.get('errorlist')}\nQUERY: {term[:300]}")
        return r.get("querytranslation", "")

    def count(self, term, year=None):
        return int(self.esearch(term, year=year)["count"])

    def count_range(self, term, start=STUDY_START, end=STUDY_END):
        return int(self.esearch(term, mindate=start, maxdate=end)["count"])

    def count_unique_year(self, term, year):
        # [dp] matches both the electronic and the print date, so a record e-published in December and
        # printed in January matches both years; it is counted once, in the print (issue) year
        a = self.count(f"({term}) AND {year}[dp]")
        b = self.count(f"({term}) AND {year}[dp] AND {year + 1}[dp]")
        return a - b

    def pmids(self, term, year):
        # All PMIDs for one [dp] year (PubMed caps esearch at 9,999 ids per query)
        q = f"({term}) AND {year}[dp]"
        r = self.esearch(q, retmax=9999)
        if int(r["count"]) > 9999:
            raise RuntimeError(f"{year}: >9,999 records, split the query by month")
        return r["idlist"]

    def efetch_xml(self, ids):
        return self._get("efetch.fcgi", {"db": "pubmed", "id": ",".join(ids), "retmode": "xml"},
                         table="x", as_json=False)

    def mesh_record(self, heading):
        ids = self._get("esearch.fcgi", {"db": "mesh", "term": f'"{heading}"[MeSH Terms]', "retmax": 5})["esearchresult"]["idlist"]
        if not ids:
            return None
        res = self._get("esummary.fcgi", {"db": "mesh", "id": ",".join(ids)})["result"]
        for u in ids:
            d = res[u]
            if d["ds_meshterms"][0].lower() == heading.lower():
                return {"MeSH_Heading": heading, "MeSH_UI": d.get("ds_meshui"),
                        "Tree_Numbers": "; ".join(x["treenum"] for x in d.get("ds_idxlinks", []) if x.get("treenum")),
                        "Year_Introduced": d.get("ds_yearintroduced", "")}
        return None


pm = PubMed(NCBI_EMAIL, NCBI_API_KEY)

# %% [markdown]
# # Search Strategy: MeSH Major Topic Definitions (Top 5 Subspecialties)
# Each subspecialty is defined only by MeSH descriptors searched as Major Topic, built from an audited MeSH tree. Exclusions are made by listing every retained child heading (positive enumeration), never with `NOT`, and every exclusion is recorded with its reason.

# %%
# ==========================================
# 1. SUBSPECIALTY DEFINITIONS (MeSH Major Topic only, no free text)
# ==========================================
# <<SEARCH_TERMS>>

# ==========================================
# 2. EXCLUSION REGISTRY (a priori; descendant headings removed from each branch, with the reason)
# ==========================================
EXCLUSION_REGISTRY = [
    ("Neuro-oncology", "Pituitary Neoplasms", "Endocrinology/neurosurgery literature; drug trials are endocrine (acromegaly, Cushing). Craniopharyngioma is added back explicitly."),
    ("Neuro-oncology", "Central Nervous System Cysts", "Non-neoplastic (arachnoid, colloid cysts)."),
    ("Vascular/Stroke", "Hypoxia-Ischemia, Brain", "Neonatal HIE and post-cardiac-arrest injury (neonatology / neurocritical care)."),
    ("Vascular/Stroke", "Leukomalacia, Periventricular", "Neonatology."),
    ("Vascular/Stroke", "Cerebrovascular Trauma", "Trauma."),
    ("Vascular/Stroke", "Carotid Artery Injuries", "Trauma."),
    ("Vascular/Stroke", "Intracranial Hemorrhage, Traumatic", "Trauma/neurosurgery (subdural/epidural hematoma)."),
    ("Vascular/Stroke", "Subarachnoid Hemorrhage, Traumatic", "Trauma."),
    ("Vascular/Stroke", "Cerebral Hemorrhage, Traumatic", "Trauma."),
    ("Vascular/Stroke", "Vascular Headaches", "Headache medicine."),
    ("Vascular/Stroke", "Vascular Depression", "Psychiatry."),
    ("Vascular/Stroke", "Fabry Disease", "Lysosomal storage disease; enzyme-replacement trials (genetics/nephrology)."),
    ("Vascular/Stroke", "Giant Cell Arteritis", "Rheumatology."),
    ("Vascular/Stroke", "Microscopic Polyangiitis", "Rheumatology/nephrology."),
    ("Vascular/Stroke", "Pituitary Apoplexy", "Endocrinology/neurosurgery."),
    ("Movement Disorders", "Akathisia, Drug-Induced", "Psychiatric drug adverse effect."),
    ("Movement Disorders", "Angelman Syndrome", "Genetic neurodevelopmental disorder."),
    ("Neuromuscular", "Fatigue Syndrome, Chronic", "ME/CFS, not a neuromuscular disease in practice."),
    ("Neuromuscular", "Poliomyelitis", "Infectious disease / vaccine trials (post-polio syndrome is kept)."),
    ("Neuromuscular", "Fibromyalgia", "Rheumatology / pain medicine (1,039 trial records)."),
    ("Neuromuscular", "Myalgia", "Symptom; statin/exercise myalgia trials."),
    ("Neuromuscular", "Medial Tibial Stress Syndrome", "Sports medicine."),
    ("Neuromuscular", "Eosinophilia-Myalgia Syndrome", "Toxicology."),
    ("Neuromuscular", "Myotoxicity", "Toxicology."),
    ("Neuromuscular", "Complex Regional Pain Syndromes", "Pain medicine."),
    ("Neuromuscular", "Neuralgia", "Pain medicine (post-herpetic neuralgia, incl. zoster vaccine trials)."),
    ("Neuromuscular", "Pudendal Neuralgia", "Pain medicine."),
    ("Neuromuscular", "Sciatica", "Spine / pain medicine."),
    ("Neuromuscular", "Piriformis Muscle Syndrome", "Spine / pain medicine."),
    ("Neuromuscular", "Radiculopathy", "Spine surgery / interventional pain."),
    ("Neuromuscular", "Cauda Equina Syndrome", "Spine surgery."),
    ("Neuromuscular", "Tarlov Cysts", "Spine."),
    ("Neuromuscular", "Peripheral Nervous System Neoplasms", "Oncology (nerve-sheath tumours)."),
    ("Neuromuscular", "Neurofibromatosis 1", "Tumour-predisposition syndrome (oncology/genetics)."),
    ("Neuromuscular", "Peripheral Nerve Injuries", "Trauma / plastic surgery."),
    ("Neuromuscular", "Hand-Arm Vibration Syndrome", "Occupational medicine."),
    ("Neuromuscular", "Acrodynia", "Toxicology (mercury)."),
    ("Neuromuscular", "Diabetic Foot", "Wound care / podiatry / vascular surgery (812 trial records)."),
]
exclusion_df = pd.DataFrame(EXCLUSION_REGISTRY, columns=["Subspecialty", "Excluded_MeSH_Heading", "Rationale"])

# ==========================================
# 3. NON-PRIMARY PUBLICATION TYPES (removed at L3)
# ==========================================
EXCL_PT = ('(Review[pt] OR "Systematic Review"[pt] OR "Meta-Analysis"[pt] OR "Case Reports"[pt] OR Letter[pt] OR Comment[pt] '
           'OR Editorial[pt] OR News[pt] OR "Newspaper Article"[pt] OR "Published Erratum"[pt] OR "Retracted Publication"[pt] '
           'OR "Expression of Concern"[pt] OR Biography[pt] OR "Historical Article"[pt] OR Interview[pt] OR Lecture[pt] '
           'OR "Practice Guideline"[pt] OR Guideline[pt] OR "Consensus Development Conference, NIH"[pt] OR "Clinical Trial Protocol"[pt] '
           'OR "Video-Audio Media"[pt] OR Portrait[pt] OR "Personal Narrative"[pt] OR "Duplicate Publication"[pt])')

# ==========================================
# 4. LAYERS (each adds one filter to the previous one)
# ==========================================
# L0  Any MeSH heading (exploded, not necessarily major) -> context only (about the v1 scope)
# L1  MeSH Major Topic
# L2  + humans[mh]
# L3  + NOT non-primary publication types (EXCL_PT)
# L4  + english[la]                                     -> primary research output (denominator)
# L5  + "Clinical Trial"[pt] (Phase I-IV, RCT, ...)     -> clinical-trial publications (primary outcome)
LAYERS = ["L0", "L1", "L2", "L3", "L4", "L5"]
LAYER_LABEL = {"L0": "Any MeSH heading", "L1": "MeSH Major Topic", "L2": "+ Humans",
               "L3": "+ Primary research only", "L4": "+ English", "L5": "+ Clinical Trial [pt]"}


def layer(concept, L):
    c = concept
    if L == "L0":
        return c.replace("[majr]", "[mh]").replace("[majr:noexp]", "[mh:noexp]")
    if L == "L1":
        return c
    if L == "L2":
        return f"{c} AND humans[mh]"
    if L == "L3":
        return f"({c} AND humans[mh]) NOT {EXCL_PT}"
    if L == "L4":
        return f"(({c} AND humans[mh]) NOT {EXCL_PT}) AND english[la]"
    if L == "L5":
        return f'(({c} AND humans[mh]) NOT {EXCL_PT}) AND english[la] AND "Clinical Trial"[pt]'
    raise ValueError(L)


# Short display names and the combined query for each subspecialty
DISPLAY = {"Neuro-oncology": "Neuro-oncology", "Vascular Neurology/Stroke": "Vascular/Stroke",
           "Cognitive/Behavioral (Dementia)": "Cognitive/Dementia", "Movement Disorders": "Movement Disorders",
           "Neuromuscular": "Neuromuscular"}
TOP5 = list(DISPLAY.values())
CONCEPT = {DISPLAY[k]: "(" + " OR ".join(v) + ")" for k, v in SEARCH_TERMS.items()}
CONCEPT["All neurology (C10)"] = '("Nervous System Diseases"[majr])'

print("--- Search definitions (full strings for every layer are saved to the query log and the workbook) ---")
display(pd.DataFrame({"Subspecialty": TOP5,
                      "MeSH_Headings_Searched": [len(SEARCH_TERMS[k]) for k in DISPLAY],
                      "Headings_Excluded": [int((exclusion_df.Subspecialty == DISPLAY[k]).sum()) for k in DISPLAY]}))
print("\nExample: Neuro-oncology, L5 (primary outcome)\n" + layer(CONCEPT["Neuro-oncology"], "L5"))

# %%
# =====================================================================
# PART 1: EVERY QUERY MUST COME BACK WITH NO IGNORED OR UNKNOWN TERMS
# =====================================================================
translations = []
for name, concept in CONCEPT.items():
    for L in LAYERS:
        q = layer(concept, L)
        translations.append({"Subspecialty": name, "Layer": L, "Query": q, "PubMed_Translation": pm.check(q)})
pd.DataFrame(translations).to_csv(f"{OUT}/query_log_{EXTRACTION_DATE}.csv", index=False)
print(f"All {len(translations)} queries passed: no ignored or unrecognised terms.")

# =====================================================================
# PART 2: MeSH AUDIT (descriptor exists, unique ID, tree numbers, year introduced)
# =====================================================================
audit = []
for k, terms in SEARCH_TERMS.items():
    for t in terms:
        h = t.split('"')[1]
        rec = pm.mesh_record(h)
        if rec is None:
            raise QueryError(f"Not a MeSH descriptor: {h}")
        rec.update({"Subspecialty": DISPLAY[k], "Search_Tag": t.split("]")[0].split("[")[-1]})
        audit.append(rec)
mesh_audit = pd.DataFrame(audit)


def _intro(s):
    m = re.match(r"\s*(\d{4})", str(s))
    return int(m.group(1)) if m else np.nan


mesh_audit["Introduced_After_2000"] = mesh_audit["Year_Introduced"].map(_intro) > STUDY_START
mesh_audit = mesh_audit[["Subspecialty", "MeSH_Heading", "MeSH_UI", "Search_Tag", "Year_Introduced", "Introduced_After_2000", "Tree_Numbers"]]
mesh_audit.to_csv(f"{OUT}/mesh_audit.csv", index=False)
print("--- MeSH audit ---")
display(mesh_audit)

# %% [markdown]
# ### Subspecialty Selection
# The five largest subspecialties by cumulative 2000–2025 primary research output (L4) are analysed. This rule was fixed before looking at trends. Neurocritical care is not ranked because it is a care setting, not a disease category (see the last section).

# %%
rank_rows = []
ranking_defs = [(s, CONCEPT[s]) for s in TOP5] + [(k, "(" + " OR ".join(v) + ")") for k, v in RANKING_ONLY_TERMS.items()]
for name, concept in ranking_defs:
    pm.check(layer(concept, "L4"))
    rank_rows.append({"Subspecialty": name,
                      "L1_Major_Topic": pm.count_range(layer(concept, "L1")),
                      "L4_Primary_Research": pm.count_range(layer(concept, "L4")),
                      "L5_Trial_Publications": pm.count_range(layer(concept, "L5"))})

ranking = pd.DataFrame(rank_rows).sort_values("L4_Primary_Research", ascending=False).reset_index(drop=True)
ranking.index += 1
ranking["In_Top_5"] = ranking.index <= 5
ranking.to_csv(f"{OUT}/subspecialty_ranking.csv")

print("--- Cumulative 2000-2025 output by subspecialty (ranked by L4 primary research) ---")
display(ranking)
assert set(ranking.loc[ranking["In_Top_5"], "Subspecialty"]) == set(TOP5), "Top-5 rule no longer matches TOP5: revisit"

# %% [markdown]
# # Data Extraction: Annual Counts 2000-2025
# Counts for every layer (L0–L5) per subspecialty and year, plus all of neurology (`"Nervous System Diseases"[majr]`) as the denominator at the same layer. Each record is counted once, in its journal-issue year.

# %%
# =====================================================================
# PART 1: ANNUAL COUNTS FOR EVERY LAYER
# =====================================================================
# [dp] matches both the e-publication and the print date, so records that also match the next year
# (e-published in December, printed in January) are subtracted and counted in their print year.
# Count_pdat_v1_method keeps v1's year filter, which counts those records in both years.
rows = []
series = [(s, L) for s in TOP5 for L in LAYERS] + [("All neurology (C10)", L) for L in ["L1", "L4", "L5"]]

print("Starting data extraction (cached after the first run)...")
for s, L in series:
    q = layer(CONCEPT[s], L)
    for y in YEARS:
        a = pm.count(f"({q}) AND {y}[dp]")
        b = pm.count(f"({q}) AND {y}[dp] AND {y + 1}[dp]")
        rows.append({"Subspecialty": s, "Layer": L, "Year": y, "Count": a - b, "Count_pdat_v1_method": a})

df_counts = pd.DataFrame(rows)
df_counts.to_csv(f"{OUT}/annual_counts_all_layers.csv", index=False)
wide = df_counts.pivot_table(index=["Subspecialty", "Year"], columns="Layer", values="Count", aggfunc="sum").reset_index()

print("--- Neuro-oncology: annual counts by layer ---")
display(wide[wide.Subspecialty == "Neuro-oncology"].set_index("Year")[LAYERS].T)

# =====================================================================
# PART 2: ANALYSIS DATASET (one row per subspecialty-year)
# =====================================================================
den = df_counts[df_counts.Subspecialty == "All neurology (C10)"].pivot(index="Year", columns="Layer", values="Count")

# Primary research output (L4) with the all-neurology denominator
df_baseline = wide[wide.Subspecialty.isin(TOP5)][["Year", "Subspecialty", "L4"]].rename(columns={"L4": "Count"})
df_baseline["Total_Neurology_Count"] = df_baseline.Year.map(den["L4"])

# Clinical-trial publications (L5) with the all-neurology denominator
df_trials = wide[wide.Subspecialty.isin(TOP5)][["Year", "Subspecialty", "L5"]].rename(columns={"L5": "Total_Trials"})
df_trials["Total_Neurology_Trials"] = df_trials.Year.map(den["L5"])

# Merge and add the yearly metrics
df_merged = pd.merge(df_baseline, df_trials, on=["Year", "Subspecialty"], how="left")
df_merged["Share_of_Neurology"] = 100 * df_merged.Count / df_merged.Total_Neurology_Count
df_merged["Share_of_Neurology_Trials"] = 100 * df_merged.Total_Trials / df_merged.Total_Neurology_Trials
df_merged["Trial_Intensity_Ratio"] = 100 * df_merged.Total_Trials / df_merged.Count  # trials per 100 primary articles
df_merged["Year_Centered"] = df_merged.Year - STUDY_START
df_merged.to_csv(f"{OUT}/analysis_panel.csv", index=False)

print("\n--- Analysis dataset (first rows) ---")
display(df_merged.head(10))

# %% [markdown]
# # PRISMA Flow Diagram
# Cumulative 2000–2025 counts (one range query per box, so no record is counted twice). The union row is the OR of the five definitions. Report against **BIBLIO** (Montazeri et al., *Syst Rev* 2023;12:239) and document the search per **PRISMA-S**; validation is a precision estimate from a sample, not an exclusion step.

# %%
# =====================================================================
# PART 1: COUNT CASCADE (2000-2025)
# =====================================================================
UNION = "(" + " OR ".join(CONCEPT[s] for s in TOP5) + ")"
casc = []
for s, c in [(s, CONCEPT[s]) for s in TOP5] + [("Union of 5", UNION)]:
    rec = {"Subspecialty": s}
    for L in LAYERS:
        rec[L] = pm.count_range(layer(c, L))
    casc.append(rec)
cascade_raw = pd.DataFrame(casc).set_index("Subspecialty")
cascade = cascade_raw.copy()
cascade.columns = [f"{L}: {LAYER_LABEL[L]}" for L in LAYERS]
cascade.to_csv(f"{OUT}/count_cascade_2000_2025.csv")

print("--- Count cascade, 2000-2025 ---")
display(cascade)

# =====================================================================
# PART 2: OVERLAP BETWEEN SUBSPECIALTIES (L5 trial publications)
# =====================================================================
overlap = pd.DataFrame(index=TOP5, columns=TOP5, dtype=float)
for a in TOP5:
    for b in TOP5:
        overlap.loc[a, b] = pm.count_range(f"({layer(CONCEPT[a], 'L5')}) AND ({layer(CONCEPT[b], 'L5')})")
overlap_pct = overlap.div(np.diag(overlap), axis=0) * 100
overlap.to_csv(f"{OUT}/overlap_L5_counts.csv")

print("\n--- Trial publications shared between subspecialties (row %, L5, 2000-2025) ---")
display(overlap_pct.round(1))
n_union_L5 = pm.count_range(layer(UNION, "L5"))
print(f"Sum of the 5 L5 sets = {int(np.diag(overlap).sum()):,}; unique records = {n_union_L5:,}; "
      f"records in >1 subspecialty counted more than once = {int(np.diag(overlap).sum()) - n_union_L5:,}")

# %%
# ---------------------------------------------------------
# Execution Block: every number comes from the cascade above
# ---------------------------------------------------------
def fmt(n):
    return f"{int(n):,}"


U = cascade_raw.loc["Union of 5"]
pipeline_counts = {
    'years': f"{STUDY_START}–{STUDY_END}",
    'identified': fmt(U['L0']),
    'excl_major': fmt(U['L0'] - U['L1']), 'after_major': fmt(U['L1']),
    'excl_humans': fmt(U['L1'] - U['L2']), 'after_humans': fmt(U['L2']),
    'excl_pubtype': fmt(U['L2'] - U['L3']), 'after_pubtype': fmt(U['L3']),
    'excl_english': fmt(U['L3'] - U['L4']), 'after_english': fmt(U['L4']),
    'not_trial': fmt(U['L4'] - U['L5']),
    'final_trials': fmt(U['L5']),
    'per_subspecialty': {s: fmt(cascade_raw.loc[s, 'L5']) for s in TOP5},
    'validation': "Precision (PPV) from stratified random sample:\npending manual review (Validation Sample section)",
}

# Generate and render the diagram
prisma_chart = generate_prisma_flow(pipeline_counts)

# Save a high-res PNG for the manuscript submission
prisma_chart.render(f"{OUT}/flow_diagram", format='png', cleanup=True)

# Display inline in the notebook
display(prisma_chart)

# %% [markdown]
# # Overall Publication Volume Trend 2000-2025
# Primary research articles (L4) and clinical-trial publications (L5) per year, each subspecialty's share of all neurology trial publications, and trial intensity (trial publications per 100 primary research articles).

# %%
fig, axes = plt.subplots(2, 2, figsize=(18, 12))
panels = [("Count", "A. Primary research articles per year (L4)", "Number of Publications"),
          ("Total_Trials", "B. Clinical-trial publications per year (L5)", "Number of Trial Publications"),
          ("Share_of_Neurology_Trials", "C. Share of all neurology trial publications", "Share (%)"),
          ("Trial_Intensity_Ratio", "D. Trial publications per 100 primary research articles", "Trials per 100 Articles")]

for ax, (col, title, ylabel) in zip(axes.flatten(), panels):
    for s in TOP5:
        d = df_merged[df_merged.Subspecialty == s].sort_values("Year")
        ax.plot(d.Year, d[col], marker='o', markersize=4, linewidth=3.5 if s == "Neuro-oncology" else 2,
                color=PALETTE[s], label=s)
    # Shaded: automated MeSH indexing era
    ax.axvspan(2021.5, 2025.5, color='grey', alpha=0.08)
    ax.set_title(title, fontsize=15, fontweight='bold')
    ax.set_xlabel('Year', fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_xticks(range(2000, 2026, 2))
    ax.tick_params(axis='x', rotation=45)

# Master legend at the top of the figure
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=5, fontsize=13, title="Subspecialty", title_fontsize=14,
           bbox_to_anchor=(0.5, 0.955))
fig.suptitle('Publication and Clinical-Trial Output of the Top 5 Neurology Subspecialties (2000-2025)',
             fontsize=20, fontweight='bold', y=0.995)
fig.text(0.5, 0.005, "Shaded: automated MeSH indexing era (MTIA from April 2022; MTIX from 2024). C is robust to indexing changes because "
         "numerator and denominator are indexed the same way.\nD falls for every subspecialty partly because NLM assigns the Clinical Trial "
         "publication type less often over time: compare subspecialties rather than reading D as an absolute trend.",
         ha='center', fontsize=10)
plt.tight_layout(rect=[0, 0.04, 1, 0.9])
plt.savefig(f"{OUT}/fig1_counts_share_intensity.png", dpi=200, bbox_inches='tight')
plt.show()

# %% [markdown]
# ### Growth & Intensity Metrics
# Values in 2000 and 2025 for each subspecialty and for all of neurology. These are descriptive; growth rates are modelled on all 26 years in the next section.

# %%
# 1. First and last year of the study window for each subspecialty
rows = []
for s in TOP5:
    d = df_merged[df_merged.Subspecialty == s].set_index("Year")
    rows.append({"Subspecialty": s,
                 "Primary_Research_2000": d.loc[2000, "Count"], "Primary_Research_2025": d.loc[2025, "Count"],
                 "Research_Fold_Change": d.loc[2025, "Count"] / d.loc[2000, "Count"],
                 "Trials_2000": d.loc[2000, "Total_Trials"], "Trials_2025": d.loc[2025, "Total_Trials"],
                 "Trials_Fold_Change": d.loc[2025, "Total_Trials"] / d.loc[2000, "Total_Trials"],
                 "Share_of_Neurology_2000 (%)": d.loc[2000, "Share_of_Neurology"],
                 "Share_of_Neurology_2025 (%)": d.loc[2025, "Share_of_Neurology"],
                 "Share_of_Neurology_Trials_2000 (%)": d.loc[2000, "Share_of_Neurology_Trials"],
                 "Share_of_Neurology_Trials_2025 (%)": d.loc[2025, "Share_of_Neurology_Trials"],
                 "Trials_per_100_Primary_2000": d.loc[2000, "Trial_Intensity_Ratio"],
                 "Trials_per_100_Primary_2025": d.loc[2025, "Trial_Intensity_Ratio"]})

# 2. All of neurology, for reference
rows.append({"Subspecialty": "All neurology",
             "Primary_Research_2000": den.loc[2000, "L4"], "Primary_Research_2025": den.loc[2025, "L4"],
             "Research_Fold_Change": den.loc[2025, "L4"] / den.loc[2000, "L4"],
             "Trials_2000": den.loc[2000, "L5"], "Trials_2025": den.loc[2025, "L5"],
             "Trials_Fold_Change": den.loc[2025, "L5"] / den.loc[2000, "L5"],
             "Share_of_Neurology_2000 (%)": 100.0, "Share_of_Neurology_2025 (%)": 100.0,
             "Share_of_Neurology_Trials_2000 (%)": 100.0, "Share_of_Neurology_Trials_2025 (%)": 100.0,
             "Trials_per_100_Primary_2000": 100 * den.loc[2000, "L5"] / den.loc[2000, "L4"],
             "Trials_per_100_Primary_2025": 100 * den.loc[2025, "L5"] / den.loc[2025, "L4"]})

summary_df = pd.DataFrame(rows).set_index("Subspecialty")
summary_df.round(3).to_csv(f"{OUT}/growth_2000_vs_2025.csv")

print(f"--- {STUDY_START} vs {STUDY_END} (descriptive) ---")
display(summary_df.round(2))

# %% [markdown]
# # Growth Rate Models (Negative Binomial, 2000-2025)
# Negative-binomial (NB2) regression of annual counts on year (centred at 2000), dispersion estimated by maximum likelihood, Newey–West (HAC, 2 lags) standard errors. APC = annual percent change = 100 × (e<sup>β</sup> − 1).
# * **Relative growth** (primary): trial publications, offset = all neurology trial publications → APC in the share of neurology trials
# * **Translational intensity**: trial publications, offset = own primary research → APC in trials per primary article
# * **Research output growth**: primary research, offset = all neurology primary research → APC in the share of neurology research
# * **Absolute growth**: trial publications, no offset (context only; driven largely by the growth of PubMed)
#
# With 26 yearly points, p-values are not effect sizes and are not used to rank subspecialties.

# %%
# =====================================================================
# PART 1: MODEL FUNCTIONS
# =====================================================================
def fit_nb(endog, exog, offset=None, **cov):
    """NB2 by maximum likelihood, started from the Poisson solution. Tries several optimisers and
    refuses to return a non-converged fit (v1 silently reported one)."""
    import warnings
    from statsmodels.tools.sm_exceptions import ConvergenceWarning, HessianInversionWarning
    pois = sm.GLM(endog, exog, family=sm.families.Poisson(), offset=offset).fit()
    start = np.append(np.asarray(pois.params), 0.05)
    for method in ("bfgs", "newton", "nm"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ConvergenceWarning)       # convergence is checked explicitly below
                warnings.simplefilter("ignore", RuntimeWarning)           # log(negative alpha) in trial steps of the optimiser
                warnings.simplefilter("ignore", HessianInversionWarning)  # non-finite SEs are rejected below
                m = sm.NegativeBinomial(endog, exog, offset=offset).fit(start_params=start, method=method,
                                                                        maxiter=10000, disp=0, **cov)
        except Exception:
            continue
        if m.mle_retvals.get("converged", True) and np.all(np.isfinite(m.params)) and np.all(np.isfinite(m.bse)):
            return m
    raise RuntimeError("NB model did not converge with any optimiser")


def nb_apc(d, y, offset=None, cov="HAC"):
    d = d.sort_values("Year")
    X = sm.add_constant(d[["Year_Centered"]].astype(float))
    off = np.log(d[offset].astype(float)) if offset else None
    kw = dict(cov_type="HAC", cov_kwds={"maxlags": 2}) if cov == "HAC" else {}
    m = fit_nb(d[y].astype(float), X, off, **kw)
    b, (lo, hi) = m.params["Year_Centered"], m.conf_int().loc["Year_Centered"]
    return {"APC_%": 100 * (np.exp(b) - 1), "CI_low": 100 * (np.exp(lo) - 1), "CI_high": 100 * (np.exp(hi) - 1),
            "p": m.pvalues["Year_Centered"], "alpha": m.params["alpha"]}


# =====================================================================
# PART 2: ANNUAL PERCENT CHANGE FOR EACH SUBSPECIALTY AND METRIC
# =====================================================================
METRICS = [("Relative growth (share of neurology trials)", "Total_Trials", "Total_Neurology_Trials"),
           ("Translational intensity (trials per primary article)", "Total_Trials", "Count"),
           ("Research output growth (share of neurology primary research)", "Count", "Total_Neurology_Count"),
           ("Absolute growth (trial publications)", "Total_Trials", None)]
res = []
for s in TOP5:
    d = df_merged[df_merged.Subspecialty == s]
    for label, yv, off in METRICS:
        res.append({"Subspecialty": s, "Metric": label, **nb_apc(d, yv, off)})
apc = pd.DataFrame(res)
apc.to_csv(f"{OUT}/apc_by_subspecialty.csv", index=False)

print("--- Annual percent change (APC, %) by subspecialty and metric ---")
display(apc.pivot(index="Subspecialty", columns="Metric", values="APC_%").loc[TOP5].round(2))
print("\n--- Full results (95% CI, HAC p-value, NB dispersion) ---")
display(apc.round(4))

# %%
# =====================================================================
# MANUSCRIPT FIGURE: SHARE OF NEUROLOGY RESEARCH vs SHARE OF NEUROLOGY TRIALS
# =====================================================================
fig, axes = plt.subplots(1, 2, figsize=(18, 6.5), sharey=True)
order_rows = (apc[apc.Metric == METRICS[0][0]].sort_values("APC_%", ascending=True).Subspecialty.tolist())
panels = [(METRICS[2][0], "Share of Neurology Primary Research (L4)"),
          (METRICS[0][0], "Share of Neurology Trial Publications (L5)")]

for ax, (metric, title) in zip(axes, panels):
    d = apc[apc.Metric == metric].set_index("Subspecialty").loc[order_rows]
    colors = ['#b71c1c' if s == 'Neuro-oncology' else '#455a64' for s in d.index]
    ax.barh(d.index, d["APC_%"], color=colors, edgecolor='black',
            xerr=[d["APC_%"] - d.CI_low, d.CI_high - d["APC_%"]], capsize=5, error_kw={'linewidth': 1.2})
    ax.axvline(0, color='black', linewidth=1)
    # Annotate bars with the APC, outside the confidence interval
    span = d.CI_high.max() - d.CI_low.min()
    for i, (v, lo, hi) in enumerate(zip(d["APC_%"], d.CI_low, d.CI_high)):
        x, ha = (hi + 0.03 * span, 'left') if v >= 0 else (lo - 0.03 * span, 'right')
        ax.text(x, i, f"{v:+.2f}%", va='center', ha=ha, fontsize=11, fontweight='bold')
    ax.set_xlim(min(d.CI_low.min(), 0) - 0.25 * span, max(d.CI_high.max(), 0) + 0.25 * span)
    ax.set_title(title, fontsize=15, fontweight='bold')
    ax.set_xlabel('Annual Percent Change, % per year (95% CI)', fontsize=12, fontweight='bold')
axes[0].set_ylabel('Neurology Subspecialty', fontsize=12, fontweight='bold')
fig.suptitle('Annual Percent Change in Share of All Neurology, 2000-2025 (Negative Binomial)',
             fontsize=18, fontweight='bold')
plt.tight_layout()
plt.savefig(f"{OUT}/fig3_apc_share_research_vs_trials.png", dpi=200, bbox_inches='tight')
plt.show()

# %% [markdown]
# ### Neuro-oncology vs Each Comparator (Interaction Model)
# One pooled NB model over all five subspecialties with neuro-oncology as reference. A ratio above 1 means the comparator grew faster than neuro-oncology. Standard errors clustered by year (shared denominator); Benjamini–Hochberg FDR across the 4 comparisons.

# %%
def pooled_contrasts(df, offset_col, label):
    d = df.copy()
    d["Subspecialty"] = pd.Categorical(d.Subspecialty, categories=TOP5)
    yv, X = patsy.dmatrices("Total_Trials ~ Year_Centered * C(Subspecialty, Treatment('Neuro-oncology'))", d,
                            return_type="dataframe")
    m = fit_nb(yv.iloc[:, 0], X, np.log(d[offset_col].astype(float)),
               cov_type="cluster", cov_kwds={"groups": np.asarray(d["Year"])})
    terms = [t for t in m.params.index if t.startswith("Year_Centered:")]
    ci = m.conf_int().loc[terms]
    out = pd.DataFrame({"Model": label,
                        "Comparator": [re.search(r"\[T\.(.*)\]", t).group(1) for t in terms],
                        "Growth_Ratio_vs_Neuro_Onc": np.exp(m.params[terms]).values,
                        "CI_low": np.exp(ci[0]).values, "CI_high": np.exp(ci[1]).values,
                        "p": m.pvalues[terms].values})
    out["p_FDR"] = multipletests(out.p, method="fdr_bh")[1]
    return out


contrasts = pd.concat([pooled_contrasts(df_merged, "Total_Neurology_Trials", "Share of neurology trials"),
                       pooled_contrasts(df_merged, "Count", "Translational intensity")])
contrasts.to_csv(f"{OUT}/neuro_onc_vs_comparators.csv", index=False)

print("--- Comparator growth relative to neuro-oncology (ratio of annual growth factors) ---")
display(contrasts.round(4))

# %% [markdown]
# # Inflection Point Comparison
# Segmented (joinpoint) NB regression of each subspecialty's share of neurology trial publications, as in NCI Joinpoint: 0–2 joinpoints chosen by **BIC**, each segment at least 4 years, no joinpoint in the first or last 3 years. The 95% CI for a single joinpoint comes from a parametric bootstrap (B = 200, seed 2025).

# %%
# =====================================================================
# PART 1: JOINPOINT FUNCTIONS
# =====================================================================
def _design(t, knots):
    return np.column_stack([np.ones_like(t), t] + [np.clip(t - k, 0, None) for k in knots])


def _fit(y, t, off, knots, alpha):
    fam = sm.families.NegativeBinomial(alpha=alpha)
    return sm.GLM(y, _design(t, knots), family=fam, offset=off).fit()


def joinpoint(y, t, off, max_jp=2, min_seg=4, edge=3, J_values=None):
    y, t, off = np.asarray(y, float), np.asarray(t, float), np.asarray(off, float)
    try:
        alpha = max(float(np.asarray(fit_nb(y, sm.add_constant(t), off).params)[-1]), 1e-8)
    except RuntimeError:
        alpha = 1e-8  # no detectable over-dispersion: Poisson limit
    cands = [k for k in t[edge:-edge]]
    best = {"k": 0, "knots": (), "bic": np.inf}
    for J in (J_values if J_values is not None else range(0, max_jp + 1)):
        for knots in combinations(cands, J):
            seg_edges = [t.min()] + list(knots) + [t.max()]
            if any(b - a < min_seg - 1 for a, b in zip(seg_edges[:-1], seg_edges[1:])):
                continue
            f = _fit(y, t, off, knots, alpha)
            bic = -2 * f.llf + (2 + 2 * J) * np.log(len(y))
            if bic < best["bic"]:
                best = {"k": J, "knots": knots, "bic": bic, "fit": f}
    f, knots = best["fit"], best["knots"]
    slopes = np.cumsum(f.params[1:])
    edges = [t.min()] + list(knots) + [t.max()]
    w = np.diff(edges) / (t.max() - t.min())
    return {"n_joinpoints": best["k"], "joinpoints": [int(STUDY_START + k) for k in knots],
            "segment_APC_%": [float(round(100 * (np.exp(s) - 1), 2)) for s in slopes],
            "AAPC_%": float(round(100 * (np.exp(np.sum(w * slopes)) - 1), 2)), "alpha": alpha, "fit": f}


def bootstrap_jp(y, t, off, res, B=200, seed=2025):
    if res["n_joinpoints"] != 1:
        return (None, None)
    rng = np.random.default_rng(seed)
    mu, a = res["fit"].fittedvalues, res["alpha"]
    locs = []
    for _ in range(B):
        n = 1 / a
        ystar = rng.negative_binomial(n, n / (n + mu))
        try:
            r = joinpoint(ystar, t, off, J_values=[1])
            locs.append(r["joinpoints"][0] - STUDY_START)
        except Exception:
            continue
    return tuple(int(STUDY_START + x) for x in np.percentile(locs, [2.5, 97.5])) if locs else (None, None)


# =====================================================================
# PART 2: JOINPOINTS FOR EACH SUBSPECIALTY
# =====================================================================
jp_rows, jp_fits = [], {}
for s in TOP5:
    d = df_merged[df_merged.Subspecialty == s].sort_values("Year")
    r = joinpoint(d.Total_Trials, d.Year_Centered, np.log(d.Total_Neurology_Trials))
    ci = bootstrap_jp(d.Total_Trials.values, d.Year_Centered.values.astype(float), np.log(d.Total_Neurology_Trials.values), r)
    jp_fits[s] = {**r, "ci": ci}
    jp_rows.append({"Subspecialty": s, "N_Joinpoints": r["n_joinpoints"], "Joinpoints": r["joinpoints"],
                    "Joinpoint_95CI (if 1)": ci, "Segment_APC_% (share of neurology trials)": r["segment_APC_%"],
                    "AAPC_% 2000-2025": r["AAPC_%"]})
jp = pd.DataFrame(jp_rows)
jp.to_csv(f"{OUT}/joinpoint_share_of_neurology_trials.csv", index=False)

print("--- Joinpoint results: share of neurology trial publications ---")
display(jp)

# %%
fig, axes = plt.subplots(3, 2, figsize=(16, 16), sharex=True)
axes = axes.flatten()

for idx, s in enumerate(TOP5):
    d = df_merged[df_merged.Subspecialty == s].sort_values("Year")
    r = jp_fits[s]
    fitted_share = 100 * np.asarray(r["fit"].fittedvalues) / d.Total_Neurology_Trials.values
    ax = axes[idx]

    # Observed share and the fitted segmented trend
    ax.scatter(d.Year, d.Share_of_Neurology_Trials, color=PALETTE[s], alpha=0.6, s=40, label='Observed')
    ax.plot(d.Year, fitted_share, color=PALETTE[s], linewidth=3, label='Joinpoint model')

    # Joinpoints (dashed) and the segment APCs
    for k in r["joinpoints"]:
        ax.axvline(k, color='crimson', linestyle='--', linewidth=2)
    if r["n_joinpoints"] == 0:
        note = f"No joinpoint (BIC)\nAPC {r['segment_APC_%'][0]:+.2f}% per year"
    else:
        ci_txt = f" (95% CI {r['ci'][0]}–{r['ci'][1]})" if r["ci"][0] is not None else ""
        note = (f"Joinpoint{'s' if r['n_joinpoints'] > 1 else ''}: {', '.join(map(str, r['joinpoints']))}{ci_txt}\n"
                f"Segment APC: {' → '.join(f'{v:+.2f}%' for v in r['segment_APC_%'])}\nAAPC {r['AAPC_%']:+.2f}%")
    # Leave empty space at the bottom of each panel for the results box
    lo_y = min(d.Share_of_Neurology_Trials.min(), fitted_share.min())
    hi_y = max(d.Share_of_Neurology_Trials.max(), fitted_share.max())
    ax.set_ylim(lo_y - 0.4 * (hi_y - lo_y), hi_y + 0.08 * (hi_y - lo_y))
    ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=10.5, va='bottom',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.9, edgecolor='#cccccc'))

    ax.set_title(s, fontsize=15, fontweight='bold')
    ax.set_ylabel('Share of Neurology Trials (%)', fontsize=12)
    ax.set_xticks(range(2000, 2026, 5))
    if idx >= 3:
        ax.set_xlabel('Year', fontsize=12)
        ax.tick_params(axis='x', labelbottom=True)

axes[5].axis('off')
handles = [plt.Line2D([], [], marker='o', linestyle='', color='#455a64', alpha=0.6, markersize=8),
           plt.Line2D([], [], color='#455a64', linewidth=3),
           plt.Line2D([], [], color='crimson', linestyle='--', linewidth=2)]
axes[5].legend(handles, ['Observed share', 'Joinpoint model (NB, BIC-selected)', 'Joinpoint'],
               loc='center', fontsize=13, frameon=False)
fig.suptitle('Inflection Points in Share of Neurology Clinical-Trial Publications (2000-2025)',
             fontsize=20, fontweight='bold', y=0.995)
plt.tight_layout(rect=[0, 0, 1, 0.97])
plt.savefig(f"{OUT}/fig4_joinpoints_share_of_trials.png", dpi=200, bbox_inches='tight')
plt.show()

# %% [markdown]
# ### Sensitivity Analyses
# Relative-growth APC re-estimated excluding 2020–2021 (COVID publication surge), for 2000–2021 only (before fully automated MeSH indexing), excluding 2025 (least complete indexing), and with v1's year filter (`pdat`, which counts boundary records twice).

# %%
sens = []
cnt_v1 = df_counts.pivot_table(index=["Subspecialty", "Year"], columns="Layer", values="Count_pdat_v1_method").reset_index()
den_v1 = cnt_v1[cnt_v1.Subspecialty == "All neurology (C10)"].set_index("Year")["L5"]
for s in TOP5:
    d = df_merged[df_merged.Subspecialty == s]
    sens.append({"Subspecialty": s, "Analysis": "Main (2000-2025)", **nb_apc(d, "Total_Trials", "Total_Neurology_Trials")})
    sens.append({"Subspecialty": s, "Analysis": "Excl. 2020-2021", **nb_apc(d[~d.Year.isin([2020, 2021])], "Total_Trials", "Total_Neurology_Trials")})
    sens.append({"Subspecialty": s, "Analysis": "2000-2021 only", **nb_apc(d[d.Year <= 2021], "Total_Trials", "Total_Neurology_Trials")})
    sens.append({"Subspecialty": s, "Analysis": "Excl. 2025", **nb_apc(d[d.Year <= 2024], "Total_Trials", "Total_Neurology_Trials")})
    dv = cnt_v1[cnt_v1.Subspecialty == s].copy()
    dv["Year_Centered"] = dv.Year - STUDY_START
    dv["Total_Neurology_Trials"] = dv.Year.map(den_v1)
    sens.append({"Subspecialty": s, "Analysis": "v1 year filter (pdat)", **nb_apc(dv, "L5", "Total_Neurology_Trials")})
sens = pd.DataFrame(sens)
sens.to_csv(f"{OUT}/sensitivity_relative_growth.csv", index=False)

print("--- Relative-growth APC (%) under each sensitivity analysis ---")
display(sens.pivot(index="Subspecialty", columns="Analysis", values="APC_%").loc[TOP5].round(2))

# %% [markdown]
# # Cross-Sectional Comparison (2021-2025)
# A snapshot of the latest five years across all nine disease-defined subspecialties (the top five plus the four used only for ranking). Each count is one range query, so each record is counted once. The outcomes are trial publications (L5) and randomized controlled trials (L5 AND `"Randomized Controlled Trial"[pt]`) per 100 primary research articles (L4), with Wilson 95% CIs. *Expected at neurology's rate* applies the trial rate of all neurology to each subspecialty's research output. Neuro-oncology is compared with each subspecialty as a rate ratio (log-normal CI, two-proportion z-test, BH-FDR within each outcome).
#
# These range counts were pulled on 2026-12-18, after the main extraction (2026-12-13). Recent-year counts can shift slightly as MEDLINE indexing completes.

# %%
# =====================================================================
# PART 1: 2021-2025 SNAPSHOT FOR ALL NINE DISEASE-DEFINED SUBSPECIALTIES
# =====================================================================
# One range query per cell (each record counted once). Research = L4 primary research,
# Trials = L5 clinical-trial publications, RCTs = L5 records also typed "Randomized Controlled Trial".
CS_START, CS_END = 2021, 2025
RCT = '"Randomized Controlled Trial"[pt]'
ALL9 = {**{s: CONCEPT[s] for s in TOP5}, **{k: "(" + " OR ".join(v) + ")" for k, v in RANKING_ONLY_TERMS.items()}}


def cs_counts(c):
    pm.check(f"{layer(c, 'L5')} AND {RCT}")
    return {"Research": pm.count_range(layer(c, "L4"), CS_START, CS_END),
            "Trials": pm.count_range(layer(c, "L5"), CS_START, CS_END),
            "RCTs": pm.count_range(f"{layer(c, 'L5')} AND {RCT}", CS_START, CS_END)}


neuro_cs = cs_counts(CONCEPT["All neurology (C10)"])
neuro_rate = neuro_cs["Trials"] / neuro_cs["Research"]
cs_rows = []
for s, c in ALL9.items():
    k = cs_counts(c)
    t_lo, t_hi = proportion_confint(k["Trials"], k["Research"], method="wilson")
    r_lo, r_hi = proportion_confint(k["RCTs"], k["Research"], method="wilson")
    cs_rows.append({"Subspecialty": s, "In_Top_5": s in TOP5, **k,
                    "Share_of_Neurology_Research (%)": 100 * k["Research"] / neuro_cs["Research"],
                    "Share_of_Neurology_Trials (%)": 100 * k["Trials"] / neuro_cs["Trials"],
                    "Trials_per_100_Research": 100 * k["Trials"] / k["Research"], "Trials_CI_low": 100 * t_lo, "Trials_CI_high": 100 * t_hi,
                    "RCTs_per_100_Research": 100 * k["RCTs"] / k["Research"], "RCTs_CI_low": 100 * r_lo, "RCTs_CI_high": 100 * r_hi,
                    "Relative_Trial_Intensity": (k["Trials"] / k["Research"]) / neuro_rate,
                    "Expected_Trials_at_Neurology_Rate": k["Research"] * neuro_rate,
                    "Trial_Shortfall": k["Research"] * neuro_rate - k["Trials"]})
cross_section = pd.DataFrame(cs_rows).sort_values("Trials_per_100_Research").reset_index(drop=True)
cross_section.to_csv(f"{OUT}/cross_section_2021_2025.csv", index=False)

print(f"--- Cross-sectional snapshot, {CS_START}-{CS_END}: all neurology = {neuro_cs['Research']:,} research articles, "
      f"{neuro_cs['Trials']:,} trial publications ({100 * neuro_rate:.2f} per 100), {neuro_cs['RCTs']:,} RCTs ---")
display(cross_section.round(2))

# =====================================================================
# PART 2: NEURO-ONCOLOGY vs EACH OTHER SUBSPECIALTY (rate ratios, BH-FDR)
# =====================================================================
cs = cross_section.set_index("Subspecialty")
no = cs.loc["Neuro-oncology"]
rr_rows = []
for outcome in ["Trials", "RCTs"]:
    for s in cs.index.drop("Neuro-oncology"):
        k1, n1, k2, n2 = no[outcome], no["Research"], cs.loc[s, outcome], cs.loc[s, "Research"]
        rr = (k1 / n1) / (k2 / n2)
        se = np.sqrt(1 / k1 - 1 / n1 + 1 / k2 - 1 / n2)
        rr_rows.append({"Outcome": f"{outcome} per research article", "Comparator": s, "Rate_Ratio_NeuroOnc_vs_Comparator": rr,
                        "CI_low": np.exp(np.log(rr) - 1.96 * se), "CI_high": np.exp(np.log(rr) + 1.96 * se),
                        "p": proportions_ztest([k1, k2], [n1, n2])[1]})
cs_rr = pd.DataFrame(rr_rows)
cs_rr["p_FDR"] = cs_rr.groupby("Outcome").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
cs_rr.to_csv(f"{OUT}/cross_section_rate_ratios.csv", index=False)

print("\n--- Neuro-oncology's rate relative to each subspecialty (below 1 = fewer per research article) ---")
display(cs_rr.round(4))

# %%
# =====================================================================
# PART 3: FIGURE - RCTs PER 100 RESEARCH ARTICLES, 2021-2025
# =====================================================================
f5 = cross_section.sort_values("RCTs_per_100_Research", ascending=False).reset_index(drop=True)
neuro_rct = 100 * neuro_cs["RCTs"] / neuro_cs["Research"]
y = np.arange(len(f5))
colors = [PALETTE["Neuro-oncology"] if s == "Neuro-oncology" else "#9e9e9e" for s in f5.Subspecialty]

fig, ax = plt.subplots(figsize=(10, 5.5))
ax.barh(y, f5.RCTs_per_100_Research, color=colors, height=0.65,
        xerr=[f5.RCTs_per_100_Research - f5.RCTs_CI_low, f5.RCTs_CI_high - f5.RCTs_per_100_Research],
        error_kw=dict(ecolor="#424242", capsize=3, lw=1))
for yi, v, hi, k, n in zip(y, f5.RCTs_per_100_Research, f5.RCTs_CI_high, f5.RCTs, f5.Research):
    ax.text(hi + 0.25, yi, f"{v:.1f}  ({k:,} / {n:,})", va="center", fontsize=9, zorder=4,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
ax.axvline(neuro_rct, color="black", ls="--", lw=1, zorder=3)
ax.text(neuro_rct + 0.15, -0.75, f"All neurology {neuro_rct:.1f}", fontsize=9, va="bottom")
ax.set_yticks(y, f5.Subspecialty)
ax.invert_yaxis()
ax.set_ylim(len(f5) - 0.5, -1.1)
ax.set_xlim(0, f5.RCTs_CI_high.max() * 1.45)
ax.grid(axis="y", visible=False)
ax.set_xlabel("RCT publications per 100 primary research articles (95% Wilson CI)")
ax.set_title(f"Randomized controlled trials per 100 research articles, {CS_START}-{CS_END}", fontweight="bold")
plt.tight_layout()
plt.savefig(f"{OUT}/fig5_cross_section_rct_rate.png", dpi=300, bbox_inches="tight")
plt.show()

shortfall = no["Research"] * neuro_cs["RCTs"] / neuro_cs["Research"] - no["RCTs"]
print(f"Neuro-oncology: {100 * no['Research'] / neuro_cs['Research']:.1f}% of neurology research, "
      f"{100 * no['Trials'] / neuro_cs['Trials']:.1f}% of trial publications, {100 * no['RCTs'] / neuro_cs['RCTs']:.1f}% of RCTs")
print(f"At neurology's RCT rate it would have {no['Research'] * neuro_cs['RCTs'] / neuro_cs['Research']:,.0f} RCTs instead of {no['RCTs']:,.0f} "
      f"(about {shortfall / (CS_END - CS_START + 1):,.0f} fewer per year)")

# %% [markdown]
# # Record-Level Dataset (One Row per Trial Publication)
# PMIDs are retrieved year by year and de-duplicated, the full PubMed XML is parsed, and each record gets **one** year (the journal issue year). Phase is assigned per record from, in order, the NLM publication type, the title, the Methods part of a structured abstract, then the first phase statement in the abstract, into mutually exclusive categories (0, I, I/II, II, II/III, III, IV, *Not stated*).

# %%
# =====================================================================
# PART 1: PARSE PubMed XML
# =====================================================================
def fetch_records(pmids, batch=200):
    recs = []
    for i in range(0, len(pmids), batch):
        xml = pm.efetch_xml(pmids[i:i + batch])
        root = ET.fromstring(xml)
        for art in root.findall(".//PubmedArticle"):
            recs.append(parse_article(art))
    return recs


def _text(el):
    return "".join(el.itertext()).strip() if el is not None else ""


def parse_article(art):
    mc = art.find("MedlineCitation")
    a = mc.find("Article")
    pmid = mc.findtext("PMID")
    # One year per record: the journal issue year (or the first year in MedlineDate)
    pd_el = a.find("Journal/JournalIssue/PubDate")
    year = pd_el.findtext("Year") if pd_el is not None else None
    if not year and pd_el is not None:
        m = re.search(r"(\d{4})", pd_el.findtext("MedlineDate") or "")
        year = m.group(1) if m else None
    sections = []
    for t in a.findall("Abstract/AbstractText"):
        sections.append(((t.get("Label") or t.get("NlmCategory") or "").upper(), _text(t)))
    pts = [p.text for p in a.findall("PublicationTypeList/PublicationType")]
    majors = []
    for mh in mc.findall("MeshHeadingList/MeshHeading"):
        d = mh.find("DescriptorName")
        if d.get("MajorTopicYN") == "Y" or any(q.get("MajorTopicYN") == "Y" for q in mh.findall("QualifierName")):
            majors.append(d.text)
    ncts = set()
    for db in mc.findall("Article/DataBankList/DataBank"):
        if (db.findtext("DataBankName") or "").lower().startswith("clinicaltrials"):
            ncts |= {x.text for x in db.findall("AccessionNumberList/AccessionNumber")}
    abstract = " ".join(s for _, s in sections)
    ncts |= set(re.findall(r"NCT\d{8}", abstract))
    doi = next((x.text for x in art.findall("PubmedData/ArticleIdList/ArticleId") if x.get("IdType") == "doi"), "")
    return {"PMID": pmid, "year": int(year) if year else None, "title": _text(a.find("ArticleTitle")),
            "journal": mc.findtext("MedlineJournalInfo/MedlineTA") or a.findtext("Journal/ISOAbbreviation"),
            "nlm_journal_id": mc.findtext("MedlineJournalInfo/NlmUniqueID"),
            "publication_types": "; ".join(pts), "major_mesh": "; ".join(dict.fromkeys(majors)),
            "language": "; ".join(x.text for x in a.findall("Language")), "doi": doi,
            "nct_ids": "; ".join(sorted(ncts)), "_sections": sections, "_pts": pts}


# =====================================================================
# PART 2: PHASE CLASSIFIER (publication type > title > abstract methods > abstract)
# =====================================================================
ROMAN = {"0": 0, "i": 1, "ii": 2, "iii": 3, "iv": 4, "1": 1, "2": 2, "3": 3, "4": 4}
PHASE_RE = re.compile(
    r"\bphase[\s\-]*(0|iv|iii|ii|i|[1-4])\s*[ab]?(?:\s*(?:/|-|–|to|and|or)\s*(?:phase[\s\-]*)?(iv|iii|ii|i|[1-4])\s*[ab]?)?(?![a-z0-9])",
    re.I)
NAMES = {0: "0", 1: "I", 2: "II", 3: "III", 4: "IV"}


def phase_from_text(text):
    for m in PHASE_RE.finditer(text or ""):
        p1 = ROMAN[m.group(1).lower()]
        p2 = ROMAN[m.group(2).lower()] if m.group(2) else None
        if p2 is not None and p2 == p1 + 1:
            return f"{NAMES[p1]}/{NAMES[p2]}"
        return NAMES[p1]
    return None


def classify_phase(rec):
    pts = set(rec["_pts"])
    ph = [n for n, lab in [(1, "Clinical Trial, Phase I"), (2, "Clinical Trial, Phase II"),
                           (3, "Clinical Trial, Phase III"), (4, "Clinical Trial, Phase IV")] if lab in pts]
    if len(ph) == 1:
        return NAMES[ph[0]], "publication type", "high"
    if len(ph) == 2 and ph[1] == ph[0] + 1:
        return f"{NAMES[ph[0]]}/{NAMES[ph[1]]}", "publication type", "high"
    p = phase_from_text(rec["title"])
    if p:
        return p, "title", "high"
    methods = " ".join(s for lab, s in rec["_sections"] if any(k in lab for k in ("METHOD", "DESIGN", "PATIENTS")))
    p = phase_from_text(methods)
    if p:
        return p, "abstract (methods)", "medium"
    p = phase_from_text(" ".join(s for _, s in rec["_sections"]))
    if p:
        return p, "abstract (first mention)", "low"
    return "Not stated", "none", "n/a"


# Quick unit checks of the phase parser
for txt, exp in [("A phase II trial of X", "II"), ("phase I/II study", "I/II"), ("Phase 1b/2 trial", "I/II"),
                 ("randomized phase 3 trial", "III"), ("phase IIb", "II"), ("phase II/III", "II/III"),
                 ("a phase I dose-escalation", "I"), ("Phase 0 window trial", "0"), ("no phase here", None)]:
    assert phase_from_text(txt) == exp, (txt, phase_from_text(txt))

# %%
# Retrieve every L5 PMID for each subspecialty, then fetch and parse the records once
membership, all_ids = {}, set()
print("Starting record retrieval (cached after the first run)...")
for s in TOP5:
    q = layer(CONCEPT[s], "L5")
    ids = set()
    for y in YEARS:
        ids |= set(pm.pmids(q, y))
    membership[s] = ids
    all_ids |= ids
    print(f"{s}: {len(ids):,} PMIDs")
all_ids = sorted(all_ids, key=int)
records = fetch_records(all_ids)
print(f"\nParsed {len(records):,} records")

# %%
# 1. One row per publication, subspecialties as TRUE/FALSE flag columns
rows = []
for r in records:
    phase, src, conf = classify_phase(r)
    row = {k: v for k, v in r.items() if not k.startswith("_")}
    row.update({"phase": phase, "phase_source": src, "phase_confidence": conf,
                "randomized": "Randomized Controlled Trial" in r["_pts"]})
    for s in TOP5:
        row[s] = r["PMID"] in membership[s]
    rows.append(row)
master = pd.DataFrame(rows)
master = master[master.year.between(STUDY_START, STUDY_END)].copy()
master["n_subspecialties"] = master[TOP5].sum(axis=1)
master["pubmed_url"] = "https://pubmed.ncbi.nlm.nih.gov/" + master.PMID + "/"
master.to_csv(f"{OUT}/trial_publications_master.csv", index=False)

# 2. Consistency check: record-level annual counts vs the count-based L5 series
chk = pd.DataFrame({s: master[master[s]].groupby("year").size() for s in TOP5}).reindex(YEARS).fillna(0).astype(int)
cb = df_merged.pivot(index="Year", columns="Subspecialty", values="Total_Trials")[TOP5]
print(f"Master dataset: {len(master):,} unique trial publications")
print("Max absolute difference, record-level vs count-based annual L5:", int((chk - cb).abs().max().max()))

print("\n--- Phase assigned ---")
display(master.phase.value_counts())
print("\n--- Phase source by confidence ---")
display(pd.crosstab(master.phase_source, master.phase_confidence))

# %% [markdown]
# # Phase Trial Comparison
# Phase-labelled trial publications by year (all five subspecialties, unique records) and by 5-year period for each subspecialty (2020–25 is 6 years). Publications with no stated phase are counted in the labels, not drawn: device, surgical, rehabilitation and behavioural trials legitimately have no phase, and phase labelling became more common over time.

# %%
order = ["0", "I", "I/II", "II", "II/III", "III", "III/IV", "IV", "Not stated"]
shown = order[:-1]
PHASE_COLORS = [matplotlib.colormaps['viridis'](x) for x in np.linspace(0, 1, len(shown))]

# Aggregate the phase-labelled trial publications by year across the five subspecialties (unique records)
labelled = master[master.phase != "Not stated"]
trials_by_year = pd.crosstab(labelled.year, labelled.phase).reindex(index=YEARS, columns=shown, fill_value=0)

# Create the stacked bar chart
ax = trials_by_year.plot(kind='bar', stacked=True, figsize=(14, 8), color=PHASE_COLORS, width=0.85, edgecolor='white')

# Customize the chart
plt.title('Phase-Labelled Clinical-Trial Publications by Year, Top 5 Subspecialties Combined (2000-2025)',
          fontsize=16, fontweight='bold')
plt.xlabel('Year', fontsize=12)
plt.ylabel('Number of Trial Publications', fontsize=12)
plt.xticks(rotation=45)
plt.legend(title='Trial Phase', loc='upper left', ncol=2)
plt.grid(axis='y', linestyle='--', alpha=0.7)
ax.grid(axis='x', visible=False)
n_ns = int((master.phase == "Not stated").sum())
plt.figtext(0.5, -0.02, f"Unique records (a publication in two subspecialties is counted once). "
            f"Publications with no stated phase are not shown (n = {n_ns:,} of {len(master):,}).", ha='center', fontsize=10)
plt.tight_layout()
plt.savefig(f"{OUT}/fig2a_phase_by_year_all.png", dpi=200, bbox_inches='tight')
plt.show()

# %%
bins = [1999, 2004, 2009, 2014, 2019, 2025]
labels = ["2000–04", "2005–09", "2010–14", "2015–19", "2020–25"]
master["period"] = pd.cut(master.year, bins=bins, labels=labels)

# A 3 x 2 grid: one panel per subspecialty, phase-labelled publications by period
fig, axes = plt.subplots(3, 2, figsize=(18, 18))
axes = axes.flatten()
phase_tab = []
for idx, s in enumerate(TOP5):
    ax = axes[idx]
    t = pd.crosstab(master[master[s]].period, master[master[s]].phase).reindex(index=labels, columns=order, fill_value=0)
    t[shown].plot(kind="bar", stacked=True, ax=ax, color=PHASE_COLORS, width=0.8, legend=False, rot=0, edgecolor='white')

    # Label: labelled / total publications, and the % with no stated phase
    for i, (lab_n, tot) in enumerate(zip(t[shown].sum(axis=1), t.sum(axis=1))):
        ax.text(i, lab_n, f"{lab_n}/{tot}\n{100 * (1 - lab_n / tot):.0f}% n.s.", ha="center", va="bottom", fontsize=10)
    ax.set_ylim(0, t[shown].sum(axis=1).max() * 1.25)
    ax.set_title(s, fontsize=15, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('Phase-Labelled Trial Publications', fontsize=12)
    ax.grid(axis='x', visible=False)
    t.insert(0, "Subspecialty", s)
    phase_tab.append(t.reset_index())

# Master legend in the empty sixth panel
axes[5].axis('off')
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in PHASE_COLORS]
axes[5].legend(handles, shown, title="Clinical Trial Phase", title_fontsize=15, fontsize=13, loc='center', ncol=2, frameon=False)
axes[5].text(0.5, 0.12, "Labels above bars: labelled / total publications\nand % with no stated phase (n.s.)",
             ha='center', fontsize=12, transform=axes[5].transAxes)
fig.suptitle('Phase-Labelled Clinical-Trial Publications by Period and Subspecialty (2000-2025)',
             fontsize=20, fontweight='bold', y=0.995)
plt.tight_layout(rect=[0, 0, 1, 0.97])
plt.savefig(f"{OUT}/fig2_phase_by_period.png", dpi=200, bbox_inches='tight')
plt.show()

phase_tab = pd.concat(phase_tab)
phase_tab.to_csv(f"{OUT}/phase_by_period.csv", index=False)

# Share of phase-labelled trials that are Phase III (or II/III), early vs late period
lab = master[~master.phase.isin(["Not stated", "0"])]
ph3 = []
for s in TOP5:
    d = lab[lab[s]]
    for per_name, mask in [("2000–2012", d.year <= 2012), ("2013–2025", d.year >= 2013)]:
        x = d[mask]
        in_period = master[s] & (master.year <= 2012 if per_name == "2000–2012" else master.year >= 2013)
        ph3.append({"Subspecialty": s, "Period": per_name, "Phase_Labelled_n": len(x),
                    "Phase_III_or_II/III_%": 100 * x.phase.isin(["III", "II/III"]).mean(),
                    "Phase_Not_Stated_% (all trials)": 100 * (master[in_period].phase == "Not stated").mean()})
print("--- Late-phase share among phase-labelled trial publications ---")
display(pd.DataFrame(ph3).round(1))

# %% [markdown]
# ### Early-Phase (First-in-Human) Share
# Share of phase-labelled trial publications that are Phase 0, I or I/II, overall and by period (Wilson 95% CI). This is a portfolio comparison, not a growth rate.

# %%
EARLY = ["0", "I", "I/II"]
lab = master[master.phase != "Not stated"]
er = []
for s in TOP5:
    for per_name, mask in [("2000–2025", lab.year > 0), ("2000–2012", lab.year <= 2012), ("2013–2025", lab.year >= 2013)]:
        d = lab[lab[s] & mask]
        k, n = int(d.phase.isin(EARLY).sum()), len(d)
        lo, hi = proportion_confint(k, n, method="wilson") if n else (np.nan, np.nan)
        er.append({"Subspecialty": s, "Period": per_name, "Early_Phase_n": k, "Phase_Labelled_n": n,
                   "Early_Phase_%": 100 * k / n if n else np.nan, "CI_low": 100 * lo, "CI_high": 100 * hi})
early = pd.DataFrame(er)
early.to_csv(f"{OUT}/early_phase_share.csv", index=False)

print("--- Early-phase share (%) of phase-labelled trial publications ---")
display(early.pivot(index="Subspecialty", columns="Period", values="Early_Phase_%").loc[TOP5].round(1))
print("\n--- With Wilson 95% CI ---")
display(early.round(1))

# %% [markdown]
# # Validation Sample (Precision)
# Stratified random sample, fixed seed: 60 records per subspecialty (30 from 2000–2012 and 30 from 2013–2025, so a drift in precision over time would show). Two reviewers independently answer four Y/N questions per record:
# 1. `subspecialty_correct`: is the subspecialty a central topic of the paper?
# 2. `is_trial`: is it a prospective interventional study in humans that reports trial data?
# 3. `primary_report`: is it the primary report of that trial's results (not a secondary, pooled or follow-up analysis)?
# 4. `phase_correct`: is the assigned phase (including "Not stated") correct?
#
# A third person settles disagreements in the `ADJ_` columns. Save the file as `validation_completed.csv` next to the notebook and re-run the scoring cell: it reports PPV (Wilson 95% CI) per subspecialty and period, and Cohen's κ.

# %%
rng_seed = 20251213
val = []
for s in TOP5:
    d = master[master[s]]
    for per_name, mask in [("2000–2012", d.year <= 2012), ("2013–2025", d.year >= 2013)]:
        val.append(d[mask].sample(n=min(30, mask.sum()), random_state=rng_seed).assign(sample_stratum=f"{s} | {per_name}"))
validation = pd.concat(val)
abstracts = {r["PMID"]: " ".join(t for _, t in r["_sections"]) for r in records}
validation = validation[["sample_stratum", "PMID", "year", "title", "journal", "phase", "phase_source",
                         "publication_types", "major_mesh", "pubmed_url"]].copy()
validation["abstract"] = validation.PMID.map(abstracts)

# Empty reviewer columns: R1, R2 and the adjudicator (ADJ), one per question
VAL_Q = ["subspecialty_correct", "is_trial", "primary_report", "phase_correct"]
for c in [f"{who}_{q}(Y/N)" for who in ["R1", "R2", "ADJ"] for q in VAL_Q] + ["notes"]:
    validation[c] = ""
validation.to_csv(f"{OUT}/validation_sample_to_review.csv", index=False)

print("--- Validation sample: records per stratum ---")
display(validation.sample_stratum.value_counts().sort_index())

# %%
# Scoring: runs once validation_completed.csv exists
def yn(x):
    return pd.Series(x).astype(str).str.strip().str.upper().str[:1].where(lambda z: z.isin(["Y", "N"]))


def kappa(a, b):
    a, b = yn(a), yn(b)
    ok = a.notna() & b.notna()
    a, b = a[ok], b[ok]
    po = (a == b).mean()
    pe = sum((a == k).mean() * (b == k).mean() for k in ["Y", "N"])
    return (po - pe) / (1 - pe) if pe < 1 else 1.0


if os.path.exists("validation_completed.csv"):
    v = pd.read_csv("validation_completed.csv", dtype=str)
    v["subspecialty"] = v.sample_stratum.str.split(" | ", regex=False).str[0]
    v["period"] = v.sample_stratum.str.split(" | ", regex=False).str[1]
    out, kap = [], []
    for q in VAL_Q:
        r1, r2, adj = yn(v[f"R1_{q}(Y/N)"]), yn(v[f"R2_{q}(Y/N)"]), yn(v[f"ADJ_{q}(Y/N)"])
        final = r1.where(r1 == r2, adj)
        unresolved = int((r1.notna() & r2.notna() & (r1 != r2) & adj.isna()).sum())
        if unresolved:
            print(f"WARNING {q}: {unresolved} disagreements without an ADJ_ value are left out")
        kap.append({"question": q, "kappa": round(kappa(r1, r2), 3), "raw_agreement_%": round(100 * (r1 == r2).mean(), 1)})
        for by in (["subspecialty"], ["subspecialty", "period"]):
            for key, g in v.assign(final=final).dropna(subset=["final"]).groupby(by):
                k, n = int((g.final == "Y").sum()), len(g)
                lo, hi = proportion_confint(k, n, method="wilson")
                out.append({"question": q, "stratum": " | ".join(key) if isinstance(key, tuple) else key,
                            "PPV_%": 100 * k / n, "CI_low": 100 * lo, "CI_high": 100 * hi, "n": n})
    ppv = pd.DataFrame(out).round(1)
    ppv.to_csv(f"{OUT}/validation_ppv.csv", index=False)
    print("--- Inter-reviewer agreement ---")
    display(pd.DataFrame(kap))
    print("\n--- Precision (PPV) ---")
    display(ppv)
else:
    print("validation_completed.csv not found yet: complete the review first.")

# %% [markdown]
# # Spreadsheet
# One workbook. The master sheet has one row per publication (PMID), with subspecialties as TRUE/FALSE columns, so a paper in two subspecialties is never duplicated, and year and phase as columns. The per-subspecialty tabs are read-only filtered copies: **edit only the master sheet**. Abstracts appear only in the validation sheet, where reviewers need them.

# %%
_ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def clean(df):
    return df.apply(lambda c: c.map(lambda v: _ILLEGAL.sub("", v) if isinstance(v, str) else v))


def build_workbook(path):
    readme = pd.DataFrame({"item": [
        "Purpose", "Extraction date", "Unit (row)", "Inclusion (L5)", "Year", "Phase", "Subspecialty flags",
        "Editing rule", "Manual columns", "Search strings", "Validation"], "detail": [
        "Clinical-trial publications for 5 neurology subspecialties, MEDLINE 2000-2025 (DRAFT v2 search terms - pending mentor sign-off)",
        EXTRACTION_DATE, "One PubMed record (PMID)",
        "Subspecialty MeSH Major Topic + humans + English + primary publication type + Clinical Trial [pt]",
        "Journal issue year (PubDate); each record counted once",
        "pt > title > abstract methods > abstract first mention; mutually exclusive categories",
        "TRUE if the record matches that subspecialty's L5 query; records can be TRUE for >1",
        "Edit only All_Trial_Publications; other tabs are generated copies",
        "study_design (primary report / secondary analysis / follow-up / pooled), include_final (Y/N), exclusion_reason, reviewer_notes",
        "See Search_Strategy and Exclusion_Registry sheets", "See Validation_Sample sheet (two independent reviewers)"]})
    cols = ["PMID", "year", "title", "journal", "phase", "phase_source", "phase_confidence", "randomized",
            "publication_types", "nct_ids"] + TOP5 + ["n_subspecialties", "major_mesh", "language", "doi", "pubmed_url"]
    m = clean(master[cols].sort_values(["year", "PMID"]).copy())
    for c in ["study_design", "include_final", "exclusion_reason", "reviewer_notes"]:
        m[c] = ""  # manual columns: study_design = primary report / secondary analysis / follow-up / pooled
    annual = (master.melt(id_vars=["PMID", "year", "phase"], value_vars=TOP5, var_name="subspecialty", value_name="flag")
              .query("flag").pivot_table(index=["subspecialty", "year"], columns="phase", values="PMID", aggfunc="count", fill_value=0)
              .reindex(columns=order, fill_value=0))
    annual["total"] = annual.sum(axis=1)
    strat = pd.DataFrame([{"Subspecialty": s, "Layer": L, "Query": layer(CONCEPT[s], L)} for s in TOP5 for L in LAYERS])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        strat.to_excel(xw, sheet_name="Search_Strategy", index=False)
        exclusion_df.to_excel(xw, sheet_name="Exclusion_Registry", index=False)
        m.to_excel(xw, sheet_name="All_Trial_Publications", index=False)
        for s in TOP5:
            m[m[s]].to_excel(xw, sheet_name=s.replace("/", "-")[:31], index=False)
        annual.reset_index().to_excel(xw, sheet_name="Annual_Counts_by_Phase", index=False)
        wide.to_excel(xw, sheet_name="Annual_Counts_by_Layer", index=False)
        overlap.to_excel(xw, sheet_name="Overlap_Matrix")
        cross_section.to_excel(xw, sheet_name="Cross_Section_2021_2025", index=False)
        cs_rr.to_excel(xw, sheet_name="Cross_Section_Rate_Ratios", index=False)
        clean(validation).to_excel(xw, sheet_name="Validation_Sample", index=False)
        for ws in xw.book.worksheets:
            ws.freeze_panes = "B2"
            ws.auto_filter.ref = ws.dimensions
    print("Workbook saved to", path)


build_workbook(f"{OUT}/NeuroTrials_2000_2025_DRAFT_v2.xlsx")

# %% [markdown]
# # Recall Check vs ClinicalTrials.gov
# Reference set: PMIDs that ClinicalTrials.gov links to **interventional** studies for each condition (reference types `RESULT` and `DERIVED`), published 2000–2025 and indexed in MEDLINE. **Concept recall** is the share found by the subspecialty definition (L1 Major Topic, and L0 any heading for comparison); **pipeline recall** is the share found at L5 among those NLM typed as Clinical Trial. The registry set is not a perfect gold standard, so treat these as relative recall; the two period columns check for drift over time.

# %%
CTGOV_CONDITIONS = {
    "Neuro-oncology": "glioma OR glioblastoma OR astrocytoma OR oligodendroglioma OR ependymoma OR medulloblastoma OR meningioma OR \"brain metastases\" OR \"brain tumor\" OR \"CNS lymphoma\"",
    "Vascular/Stroke": "stroke OR \"intracerebral hemorrhage\" OR \"subarachnoid hemorrhage\" OR \"transient ischemic attack\" OR \"intracranial aneurysm\"",
    "Cognitive/Dementia": "dementia OR \"Alzheimer disease\" OR \"frontotemporal dementia\" OR \"Lewy body dementia\"",
    "Movement Disorders": "\"Parkinson disease\" OR dystonia OR \"essential tremor\" OR \"Huntington disease\" OR \"Tourette syndrome\"",
    "Neuromuscular": "\"amyotrophic lateral sclerosis\" OR \"myasthenia gravis\" OR \"muscular dystrophy\" OR \"spinal muscular atrophy\" OR \"peripheral neuropathy\" OR \"Guillain-Barre\" OR CIDP OR myositis",
}


def ctgov_pmids(cond, max_pages=200):
    # ClinicalTrials.gov API v2: PMIDs of results publications linked to interventional studies
    url, token, pmids = "https://clinicaltrials.gov/api/v2/studies", None, set()
    for _ in range(max_pages):
        p = {"query.cond": cond, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "fields": "NCTId,ReferencesModule", "pageSize": 1000}
        if token:
            p["pageToken"] = token
        r = requests.get(url, params=p, timeout=120)
        r.raise_for_status()
        d = r.json()
        for st in d.get("studies", []):
            for ref in st.get("protocolSection", {}).get("referencesModule", {}).get("references", []):
                if ref.get("type") in ("RESULT", "DERIVED") and ref.get("pmid"):
                    pmids.add(ref["pmid"])
        token = d.get("nextPageToken")
        if not token:
            break
    return sorted(pmids, key=int)


def in_query(pmids, query, chunk=300):
    # Which of these PMIDs does a PubMed query retrieve?
    hit = set()
    for i in range(0, len(pmids), chunk):
        ids = pmids[i:i + chunk]
        r = pm.esearch(f"({' OR '.join(x + '[uid]' for x in ids)}) AND ({query})", retmax=chunk)
        hit |= set(r["idlist"])
    return hit


recall = []
for s, cond in CTGOV_CONDITIONS.items():
    gold = ctgov_pmids(cond)
    base = f"medline[sb] AND {STUDY_START}:{STUDY_END}[dp] AND humans[mh] AND english[la]"
    gold_m = sorted(in_query(gold, base), key=int)
    gold_ct = sorted(in_query(gold_m, '"Clinical Trial"[pt]'), key=int)
    c_hit = in_query(gold_m, CONCEPT[s])
    c_any = in_query(gold_m, layer(CONCEPT[s], "L0"))
    l5_hit = in_query(gold_ct, layer(CONCEPT[s], "L5"))
    early_ids = in_query(gold_m, f"{STUDY_START}:2012[dp]")
    late_ids = set(gold_m) - early_ids
    recall.append({"Subspecialty": s, "Gold_PMIDs_MEDLINE": len(gold_m),
                   "Concept_Recall_% (L1, major topic)": 100 * len(c_hit) / max(len(gold_m), 1),
                   "Concept_Recall_% (L0, any heading)": 100 * len(c_any) / max(len(gold_m), 1),
                   "L1_Recall_% 2000-2012": 100 * len(c_hit & early_ids) / max(len(early_ids), 1),
                   "L1_Recall_% 2013-2025": 100 * len(c_hit & late_ids) / max(len(late_ids), 1),
                   "Gold_Typed_Clinical_Trial": len(gold_ct),
                   "Pipeline_Recall_% (L5)": 100 * len(l5_hit) / max(len(gold_ct), 1)})
recall = pd.DataFrame(recall)
recall.to_csv(f"{OUT}/recall_vs_clinicaltrials_gov.csv", index=False)

print("--- Recall against ClinicalTrials.gov-linked publications ---")
display(recall.round(1))

# %% [markdown]
# # Neurocritical Care: Why v1 Had Zero-Count Years
# 1. v1's string used `"Intensive Care"[MeSH]`, which is **not a MeSH descriptor**. PubMed silently dropped the whole `(TBI OR Coma) AND ICU` branch, so Neurocritical Care became papers containing the literal phrase "neurocritical care".
# 2. With a few hundred such papers per year, most of them reviews and editorials, the phase-filtered counts are 0 in most years, which the 100% stacked plot drew as empty gaps.
# 3. Neurocritical care is a care setting, not a disease. Even a corrected definition (acute brain injury AND critical-care setting) gives only about 10 trial publications per year, too few for a top-5 comparison.

# %%
ncc_v1 = '"Neurocritical care"[tiab] OR (("Brain Injuries, Traumatic"[MeSH] OR "Coma"[MeSH]) AND "Intensive Care"[MeSH]) NOT "neonatal intensive care"[tiab]'
r = pm.esearch(ncc_v1)
print("PubMed warning for the v1 string:", r.get("warninglist"))

ncc_v2 = ('(("Brain Injuries"[majr] OR "Craniocerebral Trauma"[majr] OR "Subarachnoid Hemorrhage"[majr] OR "Cerebral Hemorrhage"[majr] '
          'OR "Status Epilepticus"[majr] OR "Coma"[majr] OR "Brain Death"[majr] OR "Intracranial Hypertension"[majr] OR "Brain Edema"[majr] '
          'OR "Hypoxia-Ischemia, Brain"[majr]) AND ("Critical Care"[mh] OR "Intensive Care Units"[mh] OR "Critical Illness"[mh]))')
pm.check(ncc_v2)

ncc = pd.DataFrame({"Year": YEARS,
                    "v1 string (as run)": [pm.count(ncc_v1, y) for y in YEARS],
                    "v1: literal phrase only": [pm.count('"Neurocritical care"[tiab]', y) for y in YEARS],
                    "v1 Phase III filter": [pm.count(f"({ncc_v1}) AND (\"Clinical Trial, Phase III\"[pt] OR \"phase III\"[tiab] OR \"phase 3\"[tiab])", y) for y in YEARS],
                    "v2 corrected NCC, L5 trials": [pm.count_unique_year(layer(ncc_v2, "L5"), y) for y in YEARS]})
ncc.to_csv(f"{OUT}/neurocritical_care_diagnosis.csv", index=False)

print("--- Neurocritical care: v1 vs corrected definition, by year ---")
display(ncc.set_index("Year").T)

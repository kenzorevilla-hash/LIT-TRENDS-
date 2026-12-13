# %% [markdown]
# # Neuro-Oncology vs. Major Neurology Subspecialties: Clinical-Trial Publication Output in MEDLINE, 2000–2025 (v2)
#
# **What changed from v1.** See `REVIEW_and_recommendations.md` in this folder for the full rationale.
#
# 1. **Unit of analysis is now explicit and layered.** v1 counted every PubMed record that carried a
#    subspecialty heading anywhere (basic science, case reports, reviews, letters, non-English, etc.),
#    which is why neuro-oncology was 4,000–13,500 per year. v2 reports a funnel (L0 → L5) and uses
#    **L5 = English-language, human, primary clinical-trial publications in which the subspecialty is a
#    MeSH *Major Topic*** as the primary outcome (neuro-oncology ≈ 140–230 per year).
# 2. **Top 5 subspecialties only**, chosen by a stated rule: the five largest by cumulative 2000–2025
#    primary-research output (L4) under the corrected definitions: Vascular/Stroke, Cognitive/Dementia,
#    Neuro-oncology, Neuromuscular, Movement Disorders.
# 3. **Every search string is MeSH-only, Major Topic, built from an audited MeSH tree** with an explicit
#    exclusion registry (e.g., fibromyalgia, diabetic foot, pituitary adenoma, Fabry disease). No free-text
#    terms are used for any subspecialty, so all five are retrieved the same way.
# 4. **Every query is machine-checked.** PubMed silently drops unknown terms; v1's Neurocritical Care and
#    Neuroimmunology strings contained non-existent MeSH terms. v2 stops with an error instead.
# 5. **Each record is counted in exactly one year** (print/issue year). v1's `datetype="pdat"` counted
#    ~11% of records (~17% of trial records) in two consecutive years.
# 6. **Denominators are built with the same filters** (all-neurology and all-MEDLINE at the same layer), so
#    NLM indexing changes (automated indexing from April 2022; MTIX in 2024) cancel out of shares and ratios.
# 7. **Phase is assigned per record** (publication type → title → abstract) into mutually exclusive
#    categories, instead of overlapping keyword counts that also matched reviews.
# 8. **Statistics replaced**: negative-binomial models with an estimated dispersion and an offset, robust
#    standard errors, annual percent change (APC) with 95% CIs, joinpoint selection by BIC with a minimum
#    segment length, and sensitivity analyses. No placeholder numbers anywhere; the PRISMA-style flow is drawn from computed counts.
#
# **How to run (Google Colab or local Jupyter):** set `NCBI_EMAIL` (required by NCBI) and optionally
# `NCBI_API_KEY` (raises the limit from 3 to 10 requests/s). A cold run makes ~4,000 E-utilities requests
# (~30–40 min without a key). Every request is cached in `.pubmed_cache/`, so re-runs are fast and reproducible.

# %%
import importlib, subprocess, sys
for pkg, mod in [("statsmodels", "statsmodels"), ("seaborn", "seaborn"), ("openpyxl", "openpyxl"),
                 ("graphviz", "graphviz"), ("requests", "requests"), ("scipy", "scipy")]:
    try:
        importlib.import_module(mod)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", pkg])

# %%
import os, re, json, time, sqlite3, hashlib, datetime as dt
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint
from IPython.display import display

NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")      # REQUIRED by NCBI usage policy: put your email here
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")  # optional
STUDY_START, STUDY_END = 2000, 2025
YEARS = list(range(STUDY_START, STUDY_END + 1))
OUT = "v2_outputs"
os.makedirs(OUT, exist_ok=True)
os.makedirs(".pubmed_cache", exist_ok=True)
EXTRACTION_DATE = dt.date.today().isoformat()
pd.set_option("display.width", 200)
print("Extraction date:", EXTRACTION_DATE)
import matplotlib, scipy, statsmodels
print("python", sys.version.split()[0], "| numpy", np.__version__, "| pandas", pd.__version__, "| statsmodels", statsmodels.__version__,
      "| scipy", scipy.__version__, "| matplotlib", matplotlib.__version__, "| seaborn", sns.__version__)

# %% [markdown]
# ## 1. PubMed client
# * Caches every request (SQLite) so the dataset can be frozen and re-analysed.
# * Retries with exponential backoff and **raises** on failure. v1 returned `0` on any error, so a
#   network hiccup became a real-looking zero in the data.
# * `check()` refuses any query in which PubMed ignored a term (`quotedphrasesnotfound`, `phrasesignored`)
#   or reported an error. This is the check that would have caught the v1 Neurocritical Care bug.

# %%
class QueryError(RuntimeError):
    pass


class PubMed:
    BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

    def __init__(self, email="", api_key="", cache_path=".pubmed_cache/pubmed_v2.sqlite"):
        self.email, self.api_key = email, api_key
        self.delay = 0.11 if api_key else 0.36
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
            except Exception as e:  # network / 429 / 5xx -> back off and retry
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
        """Each record counted once. [dp] matches both the electronic and the print date, so a record
        e-published in Dec Y and printed in Y+1 matches both years; it is assigned to the later
        (print/issue) year by subtracting records that also match Y+1."""
        a = self.count(f"({term}) AND {year}[dp]")
        b = self.count(f"({term}) AND {year}[dp] AND {year + 1}[dp]")
        return a - b

    def pmids(self, term, year):
        """All PMIDs for one [dp] year (PubMed caps esearch at 9,999 ids per query)."""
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
                return {"heading": heading, "mesh_ui": d.get("ds_meshui"),
                        "tree_numbers": "; ".join(x["treenum"] for x in d.get("ds_idxlinks", []) if x.get("treenum")),
                        "year_introduced": d.get("ds_yearintroduced", "")}
        return None


pm = PubMed(NCBI_EMAIL, NCBI_API_KEY)

# %% [markdown]
# ## 2. Search strategy (v2): exact strings
#
# **Rules (fixed before looking at results):**
# 1. Each subspecialty is defined **only by MeSH descriptors searched as Major Topic** (`[majr]`, exploded),
#    i.e. the disease is a central subject of the article, not a passing mention. No `[tiab]` free text,
#    so all subspecialties are retrieved the same way (v1 gave neuro-oncology free-text terms, which
#    also pick up non-MEDLINE records that the other four could never match).
# 2. The parent descriptor's MeSH tree was audited descendant-by-descendant. Descendants whose literature is
#    owned mainly by another specialty are excluded (see `EXCLUSION_REGISTRY`). Exclusion is implemented
#    by **positive enumeration**: the parent is searched with `[majr:noexp]` and every retained child is
#    listed, so a record is only lost if *all* of its in-branch major headings are excluded ones.
# 3. Headings introduced after 2000 are flagged by the audit cell below. None of the parents are; a few small
#    children are, and are reached through their older parents anyway.
#
# **Layers (each adds one filter to the previous one):**
#
# | Layer | Added filter | Role |
# |---|---|---|
# | L0 | Any MeSH heading (exploded; not necessarily major) | context only (≈ v1 scope) |
# | L1 | MeSH **Major Topic** | |
# | L2 | `humans[mh]` | |
# | L3 | NOT non-primary publication types (reviews, case reports, letters, comments, editorials, guidelines, protocols, errata, retracted…) | |
# | L4 | `english[la]` | **denominator**: primary research output |
# | L5 | `"Clinical Trial"[pt]` (explodes to Phase I–IV, RCT, controlled, pragmatic, adaptive, equivalence trials) | **primary outcome**: trial publications |

# %%
# <<SEARCH_TERMS>>

# A priori exclusions: descendant headings removed from each branch, with the reason.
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
exclusion_df = pd.DataFrame(EXCLUSION_REGISTRY, columns=["subspecialty", "excluded_mesh_heading", "rationale"])

EXCL_PT = ('(Review[pt] OR "Systematic Review"[pt] OR "Meta-Analysis"[pt] OR "Case Reports"[pt] OR Letter[pt] OR Comment[pt] '
           'OR Editorial[pt] OR News[pt] OR "Newspaper Article"[pt] OR "Published Erratum"[pt] OR "Retracted Publication"[pt] '
           'OR "Expression of Concern"[pt] OR Biography[pt] OR "Historical Article"[pt] OR Interview[pt] OR Lecture[pt] '
           'OR "Practice Guideline"[pt] OR Guideline[pt] OR "Consensus Development Conference, NIH"[pt] OR "Clinical Trial Protocol"[pt] '
           'OR "Video-Audio Media"[pt] OR Portrait[pt] OR "Personal Narrative"[pt] OR "Duplicate Publication"[pt])')

DISPLAY = {"Neuro-oncology": "Neuro-oncology", "Vascular Neurology/Stroke": "Vascular/Stroke",
           "Cognitive/Behavioral (Dementia)": "Cognitive/Dementia", "Movement Disorders": "Movement Disorders",
           "Neuromuscular": "Neuromuscular"}
TOP5 = list(DISPLAY.values())
CONCEPT = {DISPLAY[k]: "(" + " OR ".join(v) + ")" for k, v in SEARCH_TERMS.items()}
CONCEPT["All neurology (C10)"] = '("Nervous System Diseases"[majr])'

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


for name in TOP5:
    print(f"\n=== {name}: L5 (primary outcome) ===\n{layer(CONCEPT[name], 'L5')}")

# %% [markdown]
# ### 2a. Mechanical checks: every term recognised, translation logged, MeSH vintage audited

# %%
translations = []
for name, concept in CONCEPT.items():
    for L in LAYERS:
        translations.append({"subspecialty": name, "layer": L, "query": layer(concept, L),
                             "pubmed_translation": pm.check(layer(concept, L))})
pd.DataFrame(translations).to_csv(f"{OUT}/query_log_{EXTRACTION_DATE}.csv", index=False)
print(f"All {len(translations)} queries passed: no ignored or unrecognised terms.")

audit = []
for k, terms in SEARCH_TERMS.items():
    for t in terms:
        h = t.split('"')[1]
        rec = pm.mesh_record(h)
        if rec is None:
            raise QueryError(f"Not a MeSH descriptor: {h}")
        rec.update({"subspecialty": DISPLAY[k], "search_tag": t.split("]")[0].split("[")[-1]})
        audit.append(rec)
mesh_audit = pd.DataFrame(audit)


def _intro(s):
    m = re.match(r"\s*(\d{4})", str(s))
    return int(m.group(1)) if m else np.nan


mesh_audit["introduced_after_2000"] = mesh_audit["year_introduced"].map(_intro) > STUDY_START
mesh_audit.to_csv(f"{OUT}/mesh_audit.csv", index=False)
display(mesh_audit[["subspecialty", "heading", "mesh_ui", "search_tag", "year_introduced", "introduced_after_2000", "tree_numbers"]])

# %% [markdown]
# ### 2b. Why these five? Ranking of nine disease-defined subspecialties (cumulative 2000–2025)
# Selection rule, fixed in advance: the five largest by **L4 primary research output** under the corrected
# definitions. Neurocritical care is excluded from ranking because it is a care setting, not a disease category
# (Appendix A). Headache, Epilepsy, Neuroimmunology and Sleep fall below the cut.

# %%
rank_rows = []
for name, concept in list((k, CONCEPT[k]) for k in TOP5) + [(k, "(" + " OR ".join(v) + ")") for k, v in RANKING_ONLY_TERMS.items()]:
    pm.check(layer(concept, "L4"))
    rank_rows.append({"subspecialty": name, "L1 major topic": pm.count_range(layer(concept, "L1")),
                      "L4 primary research": pm.count_range(layer(concept, "L4")),
                      "L5 trial publications": pm.count_range(layer(concept, "L5"))})
ranking = pd.DataFrame(rank_rows).sort_values("L4 primary research", ascending=False).reset_index(drop=True)
ranking.index += 1
ranking["in top 5"] = ranking.index <= 5
ranking.to_csv(f"{OUT}/subspecialty_ranking.csv")
display(ranking)
assert set(ranking.loc[ranking["in top 5"], "subspecialty"]) == set(TOP5), "Top-5 rule no longer matches TOP5: revisit"

# %% [markdown]
# ## 3. Annual counts for every layer (each record counted in one year)
# Numerators: the 5 subspecialties at L0–L5. Denominators at the same layer: all neurology (`"Nervous System
# Diseases"[majr]`). `count_pdat_v1_method` repeats v1's year filter so the double counting can be seen.

# %%
rows = []
series = [(s, L) for s in TOP5 for L in LAYERS] + [("All neurology (C10)", L) for L in ["L1", "L4", "L5"]]
for s, L in series:
    q = layer(CONCEPT[s], L)
    for y in YEARS:
        a = pm.count(f"({q}) AND {y}[dp]")
        b = pm.count(f"({q}) AND {y}[dp] AND {y + 1}[dp]")
        rows.append({"subspecialty": s, "layer": L, "year": y, "n": a - b, "count_pdat_v1_method": a})
counts = pd.DataFrame(rows)
counts.to_csv(f"{OUT}/annual_counts_all_layers.csv", index=False)
wide = counts.pivot_table(index=["subspecialty", "year"], columns="layer", values="n", aggfunc="sum").reset_index()
display(wide[wide.subspecialty == "Neuro-oncology"].set_index("year")[LAYERS].T)

# %% [markdown]
# ## 4. Count cascade (PRISMA-style funnel) and overlap
# Cumulative 2000–2025 (single range query, so no year double counting). The union row is the OR of the five definitions.

# %%
UNION = "(" + " OR ".join(CONCEPT[s] for s in TOP5) + ")"
casc = []
for s, c in [(s, CONCEPT[s]) for s in TOP5] + [("Union of 5", UNION)]:
    rec = {"subspecialty": s}
    for L in LAYERS:
        rec[L] = pm.count_range(layer(c, L))
    casc.append(rec)
cascade = pd.DataFrame(casc).set_index("subspecialty")
cascade.columns = [f"{L}: {LAYER_LABEL[L]}" for L in LAYERS]
cascade.to_csv(f"{OUT}/count_cascade_2000_2025.csv")
display(cascade)

overlap = pd.DataFrame(index=TOP5, columns=TOP5, dtype=float)
for a in TOP5:
    for b in TOP5:
        overlap.loc[a, b] = pm.count_range(f"({layer(CONCEPT[a], 'L5')}) AND ({layer(CONCEPT[b], 'L5')})")
overlap_pct = overlap.div(np.diag(overlap), axis=0) * 100
overlap.to_csv(f"{OUT}/overlap_L5_counts.csv")
print("Trial publications shared between subspecialties (row %, L5, 2000-2025):")
display(overlap_pct.round(1))
n_union_L5 = pm.count_range(layer(UNION, "L5"))
print(f"Sum of the 5 L5 sets = {int(np.diag(overlap).sum()):,}; unique records = {n_union_L5:,}; "
      f"records in >1 subspecialty counted more than once = {int(np.diag(overlap).sum()) - n_union_L5:,}")

# %% [markdown]
# ### 4a. Flow diagram drawn from the computed numbers
# PRISMA 2020 is written for systematic reviews. For a bibliometric study, report against **BIBLIO**
# (Montazeri et al., *Syst Rev* 2023;12:239) and document the search per **PRISMA-S**. A PRISMA-style flow
# is still a good way to show how the analytic sample was derived, provided every box is computed.
# Validation is shown as a precision (PPV) estimate from a sample; it is not an exclusion step applied to all records.

# %%
import graphviz

U = pd.DataFrame(casc).set_index("subspecialty").loc["Union of 5"]
per = pd.DataFrame(casc).set_index("subspecialty").loc[TOP5]


def fmt(n):
    return f"{int(n):,}"


def prisma(U, per, ppv_text="Precision (PPV) from stratified random sample:\npending manual review (Section 8)"):
    g = graphviz.Digraph("flow", format="png")
    g.attr(rankdir="TB", splines="ortho", nodesep="0.4", ranksep="0.35")
    g.attr("node", shape="box", style="filled", fillcolor="#f8f9fa", fontname="Helvetica", fontsize="10")
    g.node("id", f"Identification\nMEDLINE records, {STUDY_START}–{STUDY_END}, with any MeSH heading\nfrom the 5 subspecialty branches (n = {fmt(U['L0'])})")
    steps = [("L1", "Heading not a MeSH Major Topic"), ("L2", "Not human research"),
             ("L3", "Non-primary publication type\n(review, case report, letter, comment, editorial,\nguideline, protocol, erratum, retracted, other)"),
             ("L4", "Not English")]
    prev, prev_n = "id", U["L0"]
    for i, (L, why) in enumerate(steps):
        g.node(f"p{i}", shape="point", width="0", height="0")
        g.node(f"x{i}", f"Excluded: {why}\n(n = {fmt(prev_n - U[L])})", fillcolor="#ffebee")
        g.node(L, f"Records remaining (n = {fmt(U[L])})")
        g.edge(prev, f"p{i}", dir="none"); g.edge(f"p{i}", L); g.edge(f"p{i}", f"x{i}")
        with g.subgraph() as s:
            s.attr(rank="same"); s.node(f"p{i}"); s.node(f"x{i}")
        prev, prev_n = L, U[L]
    g.node("pt", shape="point", width="0", height="0")
    g.node("xt", f"Primary research, not a clinical trial\n(kept as denominator, n = {fmt(U['L4'] - U['L5'])})", fillcolor="#fff8e1")
    g.node("inc", "Included: clinical-trial publications\n" + f"(unique n = {fmt(U['L5'])})\n" +
           "\n".join(f"• {s}: {fmt(per.loc[s, 'L5'])}" for s in TOP5) +
           "\n(categories overlap; see overlap matrix)", fillcolor="#e8f5e9")
    g.node("val", ppv_text, fillcolor="#e3f2fd")
    g.edge("L4", "pt", dir="none"); g.edge("pt", "inc"); g.edge("pt", "xt")
    with g.subgraph() as s:
        s.attr(rank="same"); s.node("pt"); s.node("xt")
    g.edge("inc", "val", style="dashed")
    return g


flow = prisma(U, per)
flow.render(f"{OUT}/flow_diagram", cleanup=True)
display(flow)

# %% [markdown]
# ## 5. Descriptive figures

# %%
sns.set_theme(style="whitegrid")
PALETTE = {"Neuro-oncology": "#b71c1c", "Vascular/Stroke": "#1f77b4", "Cognitive/Dementia": "#2ca02c",
           "Movement Disorders": "#9467bd", "Neuromuscular": "#ff7f0e"}
den = counts[(counts.subspecialty == "All neurology (C10)")].pivot(index="year", columns="layer", values="n")
panel = wide[wide.subspecialty.isin(TOP5)].copy()
panel["den_L5"] = panel.year.map(den["L5"])
panel["den_L4"] = panel.year.map(den["L4"])
panel["share_of_neurology_trials_pct"] = 100 * panel["L5"] / panel["den_L5"]
panel["trials_per_100_primary"] = 100 * panel["L5"] / panel["L4"]
panel.to_csv(f"{OUT}/analysis_panel.csv", index=False)

fig, ax = plt.subplots(1, 3, figsize=(20, 5.5))
for s in TOP5:
    d = panel[panel.subspecialty == s]
    lw = 3 if s == "Neuro-oncology" else 1.8
    ax[0].plot(d.year, d.L5, marker="o", ms=3, lw=lw, color=PALETTE[s], label=s)
    ax[1].plot(d.year, d.share_of_neurology_trials_pct, marker="o", ms=3, lw=lw, color=PALETTE[s], label=s)
    ax[2].plot(d.year, d.trials_per_100_primary, marker="o", ms=3, lw=lw, color=PALETTE[s], label=s)
ax[0].set(title="A. Clinical-trial publications per year (L5)", ylabel="Publications", xlabel="Year")
ax[1].set(title="B. Share of all neurology trial publications", ylabel="%", xlabel="Year")
ax[2].set(title="C. Trial publications per 100 primary research articles", ylabel="per 100", xlabel="Year")
ax[0].legend(frameon=False)
for a in ax:
    a.axvspan(2021.5, 2025.5, color="grey", alpha=0.08)
fig.text(0.5, -0.04, "Shaded: automated MeSH indexing era (MTIA Apr-2022; MTIX 2024). B is robust to indexing changes because numerator and "
         "denominator are indexed by the same system.\nC drifts down for every subspecialty partly because NLM assigns the Clinical Trial "
         "publication type less often over time; read C comparatively (between subspecialties), not as an absolute trend.", ha="center", fontsize=9)
plt.tight_layout(); plt.savefig(f"{OUT}/fig1_counts_share_intensity.png", dpi=200, bbox_inches="tight"); plt.show()

# %% [markdown]
# ## 6. Statistics
#
# **Model.** Negative-binomial (NB2) regression with dispersion estimated by maximum likelihood (v1 either
# failed to converge or fixed α = 1), year centred at 2000, and an offset:
#
# * **Relative growth** (primary): `L5 ~ year` with offset log(all-neurology L5). exp(β) − 1 is the
#   **annual % change (APC) in the subspecialty's share of neurology trial publications**. Because numerator
#   and denominator are indexed by the same system, changes in PubMed size and NLM indexing cancel out.
# * **Translational intensity**: `L5 ~ year` with offset log(own L4). APC in trial publications per primary
#   research article.
# * **Research output growth**: `L4 ~ year` with offset log(all-neurology L4): APC in the subspecialty's share of
#   neurology primary research.
# * **Absolute growth**: no offset (context only; driven largely by growth of PubMed itself).
#
# Standard errors are Newey–West (HAC, 2 lags) because annual counts are autocorrelated. With 26
# yearly points per subspecialty, p-values are not effect sizes and must not be used to *rank* subspecialties (v1 did).

# %%
panel["t"] = panel.year - STUDY_START


def fit_nb(endog, exog, offset=None, **cov):
    """NB2 by maximum likelihood, started from the Poisson solution; tries several optimisers and
    refuses to return a non-converged fit (v1 silently reported one)."""
    import warnings
    from statsmodels.tools.sm_exceptions import ConvergenceWarning, HessianInversionWarning
    pois = sm.GLM(endog, exog, family=sm.families.Poisson(), offset=offset).fit()
    start = np.append(np.asarray(pois.params), 0.05)
    for method in ("bfgs", "newton", "nm"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ConvergenceWarning)   # convergence is checked explicitly below
                warnings.simplefilter("ignore", RuntimeWarning)       # log(negative alpha) in trial steps of the optimiser
                warnings.simplefilter("ignore", HessianInversionWarning)  # non-finite SEs are rejected below
                m = sm.NegativeBinomial(endog, exog, offset=offset).fit(start_params=start, method=method,
                                                                        maxiter=10000, disp=0, **cov)
        except Exception:
            continue
        if m.mle_retvals.get("converged", True) and np.all(np.isfinite(m.params)) and np.all(np.isfinite(m.bse)):
            return m
    raise RuntimeError("NB model did not converge with any optimiser")


def nb_apc(d, y, offset=None, cov="HAC"):
    d = d.sort_values("year")
    X = sm.add_constant(d[["t"]].astype(float))
    off = np.log(d[offset].astype(float)) if offset else None
    kw = dict(cov_type="HAC", cov_kwds={"maxlags": 2}) if cov == "HAC" else {}
    m = fit_nb(d[y].astype(float), X, off, **kw)
    b, (lo, hi) = m.params["t"], m.conf_int().loc["t"]
    return {"APC_%": 100 * (np.exp(b) - 1), "CI_low": 100 * (np.exp(lo) - 1), "CI_high": 100 * (np.exp(hi) - 1),
            "p": m.pvalues["t"], "alpha": m.params["alpha"]}


res = []
for s in TOP5:
    d = panel[panel.subspecialty == s]
    for label, yv, off in [("Relative growth (share of neurology trials)", "L5", "den_L5"),
                           ("Translational intensity (trials per primary article)", "L5", "L4"),
                           ("Research output growth (share of neurology primary research)", "L4", "den_L4"),
                           ("Absolute growth (trial publications)", "L5", None)]:
        res.append({"subspecialty": s, "metric": label, **nb_apc(d, yv, off)})
apc = pd.DataFrame(res)
apc.to_csv(f"{OUT}/apc_by_subspecialty.csv", index=False)
display(apc.pivot(index="subspecialty", columns="metric", values="APC_%").round(2))
display(apc.round(4))

# %% [markdown]
# ### 6a. Is neuro-oncology faster than each comparator? (pooled model, interaction terms)
# One NB model over all five subspecialties: `L5 ~ t * subspecialty` with offset log(all-neurology L5) and
# neuro-oncology as reference. Each interaction is the comparator's log-slope minus neuro-oncology's.
# **Ratio < 1** means the comparator grew more slowly than neuro-oncology. Cluster-robust SEs by year (shared denominator);
# Benjamini–Hochberg FDR across the 4 comparisons.

# %%
def pooled_contrasts(df, offset_col, label):
    d = df.copy()
    d["sub"] = pd.Categorical(d.subspecialty, categories=TOP5)
    import patsy
    yv, X = patsy.dmatrices("L5 ~ t * C(sub, Treatment('Neuro-oncology'))", d, return_type="dataframe")
    m = fit_nb(yv.iloc[:, 0], X, np.log(d[offset_col].astype(float)),
               cov_type="cluster", cov_kwds={"groups": np.asarray(d["year"])})
    terms = [t for t in m.params.index if t.startswith("t:")]
    ci = m.conf_int().loc[terms]
    out = pd.DataFrame({"model": label,
                        "comparator": [re.search(r"\[T\.(.*)\]", t).group(1) for t in terms],
                        "growth_ratio_vs_neuro_onc": np.exp(m.params[terms]).values,
                        "CI_low": np.exp(ci[0]).values, "CI_high": np.exp(ci[1]).values,
                        "p": m.pvalues[terms].values})
    out["p_FDR"] = multipletests(out.p, method="fdr_bh")[1]
    return out


contrasts = pd.concat([pooled_contrasts(panel, "den_L5", "Share of neurology trials"),
                       pooled_contrasts(panel, "L4", "Translational intensity")])
contrasts.to_csv(f"{OUT}/neuro_onc_vs_comparators.csv", index=False)
display(contrasts.round(4))

# %% [markdown]
# ### 6b. Joinpoint (segmented) analysis of the relative-growth series
# Segmented NB regression on the log scale (as in NCI Joinpoint), 0–2 joinpoints at integer years, each
# segment ≥ 4 years and no joinpoint in the first or last 3 years, number of joinpoints chosen by **BIC**.
# A 95% CI for a single joinpoint's location comes from a parametric bootstrap (B = 200).
# v1 always forced exactly one break, on raw counts, with an unseeded optimiser and no minimum segment length.
# That is how it reported a neuro-oncology "inflection" in 2003, estimated from only four points.

# %%
from itertools import combinations


def _design(t, knots):
    X = np.column_stack([np.ones_like(t), t] + [np.clip(t - k, 0, None) for k in knots])
    return X


def _fit(y, t, off, knots, alpha):
    fam = sm.families.NegativeBinomial(alpha=alpha)
    return sm.GLM(y, _design(t, knots), family=fam, offset=off).fit()


def joinpoint(y, t, off, max_jp=2, min_seg=4, edge=3, J_values=None):
    y, t, off = np.asarray(y, float), np.asarray(t, float), np.asarray(off, float)
    try:
        alpha = max(float(np.asarray(fit_nb(y, sm.add_constant(t), off).params)[-1]), 1e-8)
    except RuntimeError:
        alpha = 1e-8   # no detectable over-dispersion: Poisson limit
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


jp_rows = []
for s in TOP5:
    d = panel[panel.subspecialty == s].sort_values("year")
    r = joinpoint(d.L5, d.t, np.log(d.den_L5))
    ci = bootstrap_jp(d.L5.values, d.t.values.astype(float), np.log(d.den_L5.values), r)
    jp_rows.append({"subspecialty": s, "n_joinpoints": r["n_joinpoints"], "joinpoints": r["joinpoints"],
                    "joinpoint_95CI (if 1)": ci, "segment_APC_% (share of neurology trials)": r["segment_APC_%"],
                    "AAPC_% 2000-2025": r["AAPC_%"]})
jp = pd.DataFrame(jp_rows)
jp.to_csv(f"{OUT}/joinpoint_share_of_neurology_trials.csv", index=False)
display(jp)

# %% [markdown]
# ### 6c. Sensitivity analyses (relative-growth APC)
# * excluding 2020–2021 (COVID publication surge)
# * 2000–2021 only (before fully automated MeSH indexing)
# * excluding 2025 (most recent year; least complete indexing)
# * the v1 year filter (`pdat`, double counts boundary records)

# %%
sens = []
cnt_v1 = counts.pivot_table(index=["subspecialty", "year"], columns="layer", values="count_pdat_v1_method").reset_index()
for s in TOP5:
    d = panel[panel.subspecialty == s]
    sens.append({"subspecialty": s, "analysis": "Main (2000-2025)", **nb_apc(d, "L5", "den_L5")})
    sens.append({"subspecialty": s, "analysis": "Excl. 2020-2021", **nb_apc(d[~d.year.isin([2020, 2021])], "L5", "den_L5")})
    sens.append({"subspecialty": s, "analysis": "2000-2021 only", **nb_apc(d[d.year <= 2021], "L5", "den_L5")})
    sens.append({"subspecialty": s, "analysis": "Excl. 2025", **nb_apc(d[d.year <= 2024], "L5", "den_L5")})
    dv = cnt_v1[cnt_v1.subspecialty == s].copy(); dv["t"] = dv.year - STUDY_START
    dv["den"] = dv.year.map(cnt_v1[cnt_v1.subspecialty == "All neurology (C10)"].set_index("year")["L5"])
    sens.append({"subspecialty": s, "analysis": "v1 year filter (pdat)", **nb_apc(dv, "L5", "den")})
sens = pd.DataFrame(sens)
sens.to_csv(f"{OUT}/sensitivity_relative_growth.csv", index=False)
display(sens.pivot(index="subspecialty", columns="analysis", values="APC_%").round(2))

# %% [markdown]
# ## 7. Record-level dataset: one row per clinical-trial publication (the "big spreadsheet")
# PMIDs are retrieved year by year (PubMed returns at most 9,999 ids per query) and de-duplicated.
# The full XML is parsed and each record gets **one** year: the journal issue year (`PubDate`),
# or the first year in `MedlineDate`. Records whose issue year falls outside 2000–2025 are dropped.
#
# **Phase** is assigned from, in order: (1) NLM publication types, (2) the title, (3) the Methods/Design part of a
# structured abstract, (4) the first phase statement in the abstract. Categories are mutually exclusive:
# 0, I, I/II, II, II/III, III, IV, *Not stated*. Many non-drug trials (surgery, devices, rehabilitation,
# behavioural) legitimately have no phase. `phase_source` and `phase_confidence` tell the reviewers which
# records to check first.

# %%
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


# quick unit checks of the phase parser
for txt, exp in [("A phase II trial of X", "II"), ("phase I/II study", "I/II"), ("Phase 1b/2 trial", "I/II"),
                 ("randomized phase 3 trial", "III"), ("phase IIb", "II"), ("phase II/III", "II/III"),
                 ("a phase I dose-escalation", "I"), ("Phase 0 window trial", "0"), ("no phase here", None)]:
    assert phase_from_text(txt) == exp, (txt, phase_from_text(txt))

# %%
membership, all_ids = {}, set()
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
print(f"parsed {len(records):,} records")

# %%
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

# consistency check: record-level annual counts vs count-based L5
chk = pd.DataFrame({s: master[master[s]].groupby("year").size() for s in TOP5}).reindex(YEARS).fillna(0).astype(int)
cb = panel.pivot(index="year", columns="subspecialty", values="L5")[TOP5]
print("Max absolute difference, record-level vs count-based annual L5:", int((chk - cb).abs().max().max()))
display(master.phase.value_counts())
display(pd.crosstab(master.phase_source, master.phase_confidence))

# %% [markdown]
# ### 7a. Phase composition: counts by 5-year period (not 100% stacks of tiny numbers)
# v1 plotted yearly 100% stacked areas. A year with 0 trials becomes a blank gap, and a year with
# 1 trial becomes a 100% bar. Pooling into periods and printing *n* fixes both problems.
# Bars show phase-labelled publications only. "No stated phase" is printed above each bar because it dominates the
# non-oncology fields (device, surgical, rehabilitation and behavioural trials, and secondary analyses, have no phase),
# and it shrinks over time. Phase *trends* therefore partly reflect labelling practice.

# %%
bins = [1999, 2004, 2009, 2014, 2019, 2025]
labels = ["2000–04", "2005–09", "2010–14", "2015–19", "2020–25"]
order = ["0", "I", "I/II", "II", "II/III", "III", "III/IV", "IV", "Not stated"]
shown = order[:-1]
colors = ["#000004", "#440154", "#3b528b", "#21918c", "#5ec962", "#fde725", "#fdae61", "#f46d43"]
master["period"] = pd.cut(master.year, bins=bins, labels=labels)
fig, axes = plt.subplots(1, 5, figsize=(26, 5.8))
phase_tab = []
for ax, s in zip(axes, TOP5):
    t = pd.crosstab(master[master[s]].period, master[master[s]].phase).reindex(index=labels, columns=order, fill_value=0)
    t[shown].plot(kind="bar", stacked=True, ax=ax, color=colors, width=0.8, legend=False, rot=0)
    for i, (lab_n, tot) in enumerate(zip(t[shown].sum(axis=1), t.sum(axis=1))):
        ax.text(i, lab_n, f"{lab_n}/{tot}\n{100 * (1 - lab_n / tot):.0f}% n.s.", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylim(0, t[shown].sum(axis=1).max() * 1.25)
    ax.set(title=s, xlabel="", ylabel="Phase-labelled trial publications")
    t.insert(0, "subspecialty", s); phase_tab.append(t.reset_index())
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colors]
fig.legend(handles, shown, title="Phase", ncol=len(shown), loc="lower center", bbox_to_anchor=(0.5, -0.06))
plt.suptitle("Phase-labelled clinical-trial publications by period (labels above bars: labelled/total and % with no stated phase)", fontweight="bold")
plt.tight_layout(rect=[0, 0.04, 1, 1]); plt.savefig(f"{OUT}/fig2_phase_by_period.png", dpi=200, bbox_inches="tight"); plt.show()
phase_tab = pd.concat(phase_tab)
phase_tab.to_csv(f"{OUT}/phase_by_period.csv", index=False)

# share of phase-labelled trials that are Phase III (or II/III), early vs late period
lab = master[~master.phase.isin(["Not stated", "0"])]
ph3 = []
for s in TOP5:
    d = lab[lab[s]]
    for per_name, mask in [("2000–2012", d.year <= 2012), ("2013–2025", d.year >= 2013)]:
        x = d[mask]
        ph3.append({"subspecialty": s, "period": per_name, "phase_labelled_n": len(x),
                    "phase_III_or_II/III_%": 100 * x.phase.isin(["III", "II/III"]).mean(),
                    "phase_not_stated_% (all trials)": 100 * (master[master[s] & (master.year <= 2012 if per_name == '2000–2012' else master.year >= 2013)].phase == "Not stated").mean()})
display(pd.DataFrame(ph3).round(1))

# %% [markdown]
# ### 7a-2. Early-phase (first-in-human) intensity: an alternative, testable meaning of "translating"
# Share of phase-labelled trial publications that are Phase 0, I or I/II, overall and by period (Wilson 95% CI).
# If neuro-oncology is distinctive, this is where it should show. It is a portfolio comparison, not a growth rate.

# %%
EARLY = ["0", "I", "I/II"]
lab = master[master.phase != "Not stated"]
er = []
for s in TOP5:
    for per_name, mask in [("2000–2025", lab.year > 0), ("2000–2012", lab.year <= 2012), ("2013–2025", lab.year >= 2013)]:
        d = lab[lab[s] & mask]
        k, n = int(d.phase.isin(EARLY).sum()), len(d)
        lo, hi = proportion_confint(k, n, method="wilson") if n else (np.nan, np.nan)
        er.append({"subspecialty": s, "period": per_name, "early_phase_n": k, "phase_labelled_n": n,
                   "early_phase_%": 100 * k / n if n else np.nan, "CI_low": 100 * lo, "CI_high": 100 * hi})
early = pd.DataFrame(er)
early.to_csv(f"{OUT}/early_phase_share.csv", index=False)
display(early.pivot(index="subspecialty", columns="period", values="early_phase_%").round(1))
display(early.round(1))

# %% [markdown]
# ### 7b. Spreadsheet (one workbook)
# **Design:** one *master* sheet with one row per publication (PMID), subspecialties as TRUE/FALSE flag
# columns (one paper can belong to two subspecialties, so it is never duplicated), and year and phase as
# columns, not separate tabs. The per-subspecialty tabs are read-only filtered copies for browsing; **edit only the master**.
# Abstract text is kept out of the master to keep it readable, and appears only in the validation sheet, where reviewers need it.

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
    strat = pd.DataFrame([{"subspecialty": s, "layer": L, "query": layer(CONCEPT[s], L)} for s in TOP5 for L in LAYERS])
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
        if "validation" in globals():
            clean(validation).to_excel(xw, sheet_name="Validation_Sample", index=False)
        for ws in xw.book.worksheets:
            ws.freeze_panes = "B2"
            ws.auto_filter.ref = ws.dimensions
    print("wrote", path)

# %% [markdown]
# ## 8. Validation sample: how we *know* the search is right (precision)
# Stratified random sample: 60 records per subspecialty (30 from 2000–2012, 30 from 2013–2025, so a drift in
# precision over time would show), fixed seed. Two reviewers independently answer four questions per record (Y/N):
# 1. `subspecialty_correct`: is the subspecialty a central topic of the paper?
# 2. `is_trial`: is it a prospective interventional study in humans that reports trial data?
# 3. `primary_report`: is it the primary report of that trial's results (not a secondary/post-hoc, pooled, or long-term follow-up analysis)?
# 4. `phase_correct`: is the assigned phase (including "Not stated") correct?
#
# Disagreements go to a third person, who fills `ADJ_<question>(Y/N)`. Save the file as `validation_completed.csv` next to
# the notebook and re-run the next cell: it reports PPV with a Wilson 95% CI per subspecialty and per period, and Cohen's κ.

# %%
rng_seed = 20251213
val = []
for s in TOP5:
    d = master[master[s]]
    for per_name, mask in [("2000–2012", d.year <= 2012), ("2013–2025", d.year >= 2013)]:
        val.append(d[mask].sample(n=min(30, mask.sum()), random_state=rng_seed).assign(sample_stratum=f"{s} | {per_name}"))
validation = pd.concat(val)
abstracts = {r["PMID"]: " ".join(t for _, t in r["_sections"]) for r in records}
validation = validation[["sample_stratum", "PMID", "year", "title", "journal", "phase", "phase_source", "publication_types", "major_mesh", "pubmed_url"]].copy()
validation["abstract"] = validation.PMID.map(abstracts)
VAL_Q = ["subspecialty_correct", "is_trial", "primary_report", "phase_correct"]
for c in [f"{who}_{q}(Y/N)" for who in ["R1", "R2", "ADJ"] for q in VAL_Q] + ["notes"]:
    validation[c] = ""
validation.to_csv(f"{OUT}/validation_sample_to_review.csv", index=False)
print(validation.sample_stratum.value_counts().sort_index())
build_workbook(f"{OUT}/NeuroTrials_2000_2025_DRAFT_v2.xlsx")

# %%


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
    display(pd.DataFrame(kap)); display(ppv)
else:
    print("validation_completed.csv not found yet: complete the review first.")

# %% [markdown]
# ## 9. Recall check against ClinicalTrials.gov (how many real trial reports do we miss?)
# Gold standard: PMIDs that ClinicalTrials.gov links to **interventional** studies for the condition (reference types
# `RESULT` and `DERIVED`), published 2000–2025 and indexed in MEDLINE. We report two recalls separately:
# * **concept recall**: share of these PMIDs retrieved by the subspecialty definition at L1 (Major Topic), and
# * **pipeline recall**: share retrieved at L5, among gold PMIDs that NLM typed as `Clinical Trial`.
#
# The registry set is not a perfect gold standard (it includes secondary analyses and misses unregistered trials),
# and CT.gov condition search is broad (e.g. atrial-fibrillation trials list "stroke" as a condition), so treat this as
# *relative recall*. Comparing the Major Topic (L1) and any-heading (L0) columns shows the precision/recall trade-off;
# the two period columns check whether recall drifts over time (drift would bias trends).

# %%
CTGOV_CONDITIONS = {
    "Neuro-oncology": "glioma OR glioblastoma OR astrocytoma OR oligodendroglioma OR ependymoma OR medulloblastoma OR meningioma OR \"brain metastases\" OR \"brain tumor\" OR \"CNS lymphoma\"",
    "Vascular/Stroke": "stroke OR \"intracerebral hemorrhage\" OR \"subarachnoid hemorrhage\" OR \"transient ischemic attack\" OR \"intracranial aneurysm\"",
    "Cognitive/Dementia": "dementia OR \"Alzheimer disease\" OR \"frontotemporal dementia\" OR \"Lewy body dementia\"",
    "Movement Disorders": "\"Parkinson disease\" OR dystonia OR \"essential tremor\" OR \"Huntington disease\" OR \"Tourette syndrome\"",
    "Neuromuscular": "\"amyotrophic lateral sclerosis\" OR \"myasthenia gravis\" OR \"muscular dystrophy\" OR \"spinal muscular atrophy\" OR \"peripheral neuropathy\" OR \"Guillain-Barre\" OR CIDP OR myositis",
}


def ctgov_pmids(cond, max_pages=200):
    url, token, pmids = "https://clinicaltrials.gov/api/v2/studies", None, set()
    for _ in range(max_pages):
        p = {"query.cond": cond, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "fields": "NCTId,ReferencesModule", "pageSize": 1000}
        if token:
            p["pageToken"] = token
        r = requests.get(url, params=p, timeout=120); r.raise_for_status(); d = r.json()
        for st in d.get("studies", []):
            for ref in st.get("protocolSection", {}).get("referencesModule", {}).get("references", []):
                if ref.get("type") in ("RESULT", "DERIVED") and ref.get("pmid"):
                    pmids.add(ref["pmid"])
        token = d.get("nextPageToken")
        if not token:
            break
    return sorted(pmids, key=int)


def in_query(pmids, query, chunk=300):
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
    recall.append({"subspecialty": s, "gold_PMIDs_MEDLINE": len(gold_m),
                   "concept_recall_% (L1, major topic)": 100 * len(c_hit) / max(len(gold_m), 1),
                   "concept_recall_% (L0, any heading)": 100 * len(c_any) / max(len(gold_m), 1),
                   "L1 recall_% 2000-2012": 100 * len(c_hit & early_ids) / max(len(early_ids), 1),
                   "L1 recall_% 2013-2025": 100 * len(c_hit & late_ids) / max(len(late_ids), 1),
                   "gold_typed_Clinical_Trial": len(gold_ct), "pipeline_recall_% (L5)": 100 * len(l5_hit) / max(len(gold_ct), 1)})
recall = pd.DataFrame(recall)
recall.to_csv(f"{OUT}/recall_vs_clinicaltrials_gov.csv", index=False)
display(recall.round(1))

# %% [markdown]
# ## Appendix A. Why Neurocritical Care had zero-count years in v1
# 1. v1's string used `"Intensive Care"[MeSH]`, which is **not a MeSH descriptor** (the descriptor is *Critical Care*;
#    *Intensive Care Units* is a separate one). PubMed reported "quoted phrase not found" and silently dropped the
#    whole `(TBI OR Coma) AND ICU` branch. Neurocritical care was therefore only papers containing the literal
#    phrase "neurocritical care", which grew because the phrase caught on (Neurocritical Care Society 2002, journal
#    2004), not because the field grew. This also produced its 18% "CAGR" and IRR 1.12.
# 2. With roughly 7–450 such papers per year, most of them reviews and editorials, the phase-filtered counts are 0 in most years.
#    The 100% stacked plot then divided 0 by (0 + 1e-9), which draws as an empty gap. One trial in a year draws as 100%.
# 3. `get_pubmed_count()` returned 0 on any network error, so some zeros may not even be real.
#
# Neurocritical care is a care setting, not a disease, so a disease-MeSH strategy does not fit it. A defensible
# definition is *acute brain injury condition (major topic) AND critical-care setting MeSH*. Even then it is far too
# small (≈ 10 trial publications/yr) for a top-5 comparison, so it is dropped (see the review document).

# %%
ncc_v1 = '"Neurocritical care"[tiab] OR (("Brain Injuries, Traumatic"[MeSH] OR "Coma"[MeSH]) AND "Intensive Care"[MeSH]) NOT "neonatal intensive care"[tiab]'
r = pm.esearch(ncc_v1)
print("PubMed warning for the v1 string:", r.get("warninglist"))
ncc_v2 = ('(("Brain Injuries"[majr] OR "Craniocerebral Trauma"[majr] OR "Subarachnoid Hemorrhage"[majr] OR "Cerebral Hemorrhage"[majr] '
          'OR "Status Epilepticus"[majr] OR "Coma"[majr] OR "Brain Death"[majr] OR "Intracranial Hypertension"[majr] OR "Brain Edema"[majr] '
          'OR "Hypoxia-Ischemia, Brain"[majr]) AND ("Critical Care"[mh] OR "Intensive Care Units"[mh] OR "Critical Illness"[mh]))')
pm.check(ncc_v2)
ncc = pd.DataFrame({"year": YEARS,
                    "v1 string (as run)": [pm.count(ncc_v1, y) for y in YEARS],
                    "v1: literal phrase only": [pm.count('"Neurocritical care"[tiab]', y) for y in YEARS],
                    "v1 Phase III filter": [pm.count(f"({ncc_v1}) AND (\"Clinical Trial, Phase III\"[pt] OR \"phase III\"[tiab] OR \"phase 3\"[tiab])", y) for y in YEARS],
                    "v2 corrected NCC, L5 trials": [pm.count_unique_year(layer(ncc_v2, "L5"), y) for y in YEARS]})
ncc.to_csv(f"{OUT}/neurocritical_care_diagnosis.csv", index=False)
display(ncc.set_index("year").T)

# %% [markdown]
# ## Appendix B. Methods paragraph (template: fill in the bracketed values from the outputs above)
# *Data source and search.* We searched MEDLINE via PubMed E-utilities on [EXTRACTION_DATE] for records published
# 2000–2025. Each subspecialty was defined by MeSH descriptors searched as Major Topic after a descendant-level audit of
# the MeSH tree, with a priori exclusion of descendant headings whose literature is predominantly owned by other
# specialties (Supplementary Table S1). Records were restricted to human studies in English, excluding non-primary
# publication types (Supplementary Table S2). Clinical-trial publications were those indexed with the Clinical Trial
# publication type (including Phase I–IV and randomized controlled trials). Each record was assigned to the year of its
# journal issue. Phase was assigned from publication type, title or abstract into mutually exclusive categories.
# *Validation.* Two reviewers independently assessed a stratified random sample of [300] records (precision [x]%, 95% CI
# [..]; κ = [..]); recall was estimated against ClinicalTrials.gov-linked publications ([x]%).
# *Analysis.* Annual counts were modelled with negative-binomial regression (dispersion estimated by maximum likelihood;
# Newey–West standard errors) using the log of all neurology clinical-trial publications as offset, yielding the annual
# percent change (APC) in each subspecialty's share. Differences in trend versus neuro-oncology were tested with
# interaction terms (cluster-robust SEs; Benjamini–Hochberg FDR). Joinpoints (0–2, minimum 4 years per segment) were
# selected by BIC. Sensitivity analyses excluded 2020–2021 and 2025, and restricted to 2000–2021 (before automated MeSH indexing).

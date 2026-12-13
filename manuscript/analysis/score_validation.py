"""Score the 300-record precision sample (Supplementary Table S6).

Reads the Validation_Sample sheet of NeuroTrials_2000_2025_DRAFT_v2.xlsx after two
independent reviewers (R1, R2) and, where they disagree, an adjudicator (ADJ) have
entered Y/N for each of the four questions. For each question it reports:
  * Cohen's kappa and raw agreement between R1 and R2 (records both answered);
  * the final answer = R1/R2 when they agree, otherwise ADJ;
  * PPV = share of final 'Y', with a Wilson 95% CI, overall and by field and period.

Usage:  python score_validation.py NeuroTrials_2000_2025_DRAFT_v2.xlsx [out.csv]
Stops with an error if any record lacks a final answer, so a half-finished review is
never reported as a precision estimate.
"""
import sys
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

QUESTIONS = {
    'subspecialty_correct': 'Field is a central topic',
    'is_trial': 'Is a clinical trial',
    'primary_report': 'Primary report of the trial',
    'phase_correct': 'Phase category correct',
}


def yn(s):
    v = s.astype(str).str.strip().str.upper().str[:1]
    return v.where(v.isin(['Y', 'N']))


def cohen_kappa(a, b):
    m = a.notna() & b.notna()
    a, b = a[m], b[m]
    n = len(a)
    if n == 0:
        return np.nan, np.nan, 0
    po = (a == b).mean()
    pe = sum((a == c).mean() * (b == c).mean() for c in ('Y', 'N'))
    k = np.nan if pe == 1 else (po - pe) / (1 - pe)
    return k, po, n


def ppv(final):
    x, n = int((final == 'Y').sum()), int(final.notna().sum())
    lo, hi = proportion_confint(x, n, method='wilson') if n else (np.nan, np.nan)
    return x, n, x / n if n else np.nan, lo, hi


def main(path, out=None):
    v = pd.read_excel(path, sheet_name='Validation_Sample')
    v['field'] = v.sample_stratum.str.split('|').str[0].str.strip()
    v['period'] = v.sample_stratum.str.split('|').str[1].str.strip()
    rows, missing = [], []
    for q, label in QUESTIONS.items():
        r1, r2 = yn(v[f'R1_{q}(Y/N)']), yn(v[f'R2_{q}(Y/N)'])
        adj = yn(v[f'ADJ_{q}(Y/N)'])
        final = r1.where(r1 == r2, adj)
        if final.isna().any():
            missing.append((q, int(final.isna().sum())))
        k, po, nk = cohen_kappa(r1, r2)
        for grp, sub in [('All fields', v.index)] + \
                [(f, v.index[v.field == f]) for f in v.field.unique()] + \
                [(p, v.index[v.period == p]) for p in v.period.unique()]:
            x, n, p_, lo, hi = ppv(final.loc[sub])
            rows.append(dict(question=label, group=grp, yes=x, n=n, ppv_pct=100 * p_,
                             ci_lo_pct=100 * lo, ci_hi_pct=100 * hi,
                             kappa=k if grp == 'All fields' else np.nan,
                             agreement_pct=100 * po if grp == 'All fields' else np.nan,
                             n_double_reviewed=nk if grp == 'All fields' else np.nan))
    if missing:
        sys.exit('Review incomplete; records without a final answer: %s' % missing)
    t = pd.DataFrame(rows).round(2)
    if out:
        t.to_csv(out, index=False)
    print(t.to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)

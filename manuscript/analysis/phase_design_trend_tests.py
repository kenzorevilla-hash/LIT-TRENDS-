"""Tests of change in neuro-oncology phase and design proportions (manuscript section 3.4).

Cochran-Armitage test for trend across the five periods (scores 1-5) and Pearson chi-square
(no continuity correction) for 2000-2012 vs 2013-2025, with Wilson 95% CIs.
Late phase = II/III, III or III/IV, matching the counts in Table 3.

Usage: python phase_design_trend_tests.py NeuroTrials_2000_2025_DRAFT_v2.xlsx
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.proportion import proportion_confint

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
BINS = [(2000, 2004, '2000–04'), (2005, 2009, '2005–09'), (2010, 2014, '2010–14'),
        (2015, 2019, '2015–19'), (2020, 2025, '2020–25')]


def ca_trend(x, n):
    x, n = np.asarray(x, float), np.asarray(n, float)
    s = np.arange(1, len(x) + 1, dtype=float)
    N, p = n.sum(), x.sum() / n.sum()
    T = (s * (x - n * p)).sum()
    V = p * (1 - p) * ((n * s * s).sum() - (n * s).sum() ** 2 / N)
    z = T / np.sqrt(V)
    return z, 2 * stats.norm.sf(abs(z))


def main(workbook):
    no = pd.read_excel(workbook, sheet_name='Neuro-oncology')
    no['phase'] = no.phase.astype(str)
    no['period'] = no.year.map(lambda y: next(l for a, b, l in BINS if a <= y <= b))
    no['half'] = np.where(no.year <= 2012, '2000–2012', '2013–2025')
    no['labelled'] = no.phase != 'Not stated'
    no['early'] = no.phase.isin(['0', 'I', 'I/II'])
    no['late'] = no.phase.isin(['II/III', 'III', 'III/IV'])
    no['rand'] = no.randomized.astype(str).str.lower().isin(['true', '1', 'yes'])
    no['reg'] = no.nct_ids.notna() & (no.nct_ids.astype(str).str.strip() != '')
    measures = [('Early phase (0, I, I/II), % of phase-labelled', 'early', 'labelled'),
                ('Late phase (II/III, III, III/IV), % of phase-labelled', 'late', 'labelled'),
                ('Phase stated, % of trial publications', 'labelled', None),
                ('Randomised, % of trial publications', 'rand', None),
                ('Registered (NCT), % of trial publications', 'reg', None)]
    rows = []
    for label, var, den in measures:
        d = no if den is None else no[no[den]]
        g = d.groupby('period')[var].agg(['sum', 'count']).reindex([b[2] for b in BINS])
        z, p = ca_trend(g['sum'], g['count'])
        h = d.groupby('half')[var].agg(['sum', 'count'])
        chi2, p2, _, _ = stats.chi2_contingency(
            np.array([[h.loc[k, 'sum'], h.loc[k, 'count'] - h.loc[k, 'sum']] for k in h.index]), correction=False)
        r = {'measure': label}
        for k, row in g.iterrows():
            r[k] = f"{100 * row['sum'] / row['count']:.1f} ({int(row['sum'])}/{int(row['count'])})"
        for k, row in h.iterrows():
            lo, hi = proportion_confint(row['sum'], row['count'], method='wilson')
            r[k] = f"{100 * row['sum'] / row['count']:.1f} ({100 * lo:.1f}–{100 * hi:.1f})"
        r.update({'Cochran–Armitage z': round(z, 2), 'p for trend': f'{p:.2g}',
                  'chi-square (1 df), 2000–2012 vs 2013–2025': round(chi2, 2), 'p (two periods)': f'{p2:.2g}'})
        rows.append(r)
    t = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    t.to_csv(os.path.join(OUT, 'table_S7_phase_design_trend_tests.csv'), index=False)
    print(t.T.to_string())


if __name__ == '__main__':
    main(sys.argv[1])

"""Fit the manuscript's NB2 models for the definitional sensitivity analyses (Supplementary Table S5b).

Usage: python extra_sensitivity_models.py NeuroTrials_2000_2025_DRAFT_v2.xlsx
(run extra_sensitivity_queries.py first)
"""
import os, sys
import pandas as pd
from nb_models import nb_apc, pooled_contrasts, FIELDS

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')


def main(workbook):
    ac = pd.read_excel(workbook, sheet_name='Annual_Counts_by_Layer')
    allN = ac[ac.subspecialty == 'All neurology (C10)'].set_index('year')[['L4', 'L5']].astype(float)
    C = {f: ac[ac.subspecialty == f].set_index('year')[['L4', 'L5']].astype(float) for f in FIELDS}
    s = pd.read_csv(os.path.join(OUT, 'sensitivity_extra_counts.csv'))
    S = {(d, L): g.set_index('year').n.astype(float) for (d, L), g in s.groupby(['definition', 'layer'])}
    NO, NM = C['Neuro-oncology'], C['Neuromuscular']

    def minus(d):
        return pd.DataFrame({'L4': NO.L4 - S[(d, 'L4')], 'L5': NO.L5 - S[(d, 'L5')]})

    variants = {
        'Main analysis (reproduced)': (NO, NM, allN.L5, allN.L4),
        'Neuro-oncology without CNS metastases (MeSH or text)': (minus('NO_mets_union'), NM, allN.L5, allN.L4),
        'Same, metastasis trials also removed from the all-neurology denominator':
            (minus('NO_mets_union'), NM, allN.L5 - S[('NO_mets_union', 'L5')], allN.L4 - S[('NO_mets_union', 'L4')]),
        'Neuro-oncology without CNS metastases (MeSH subheading only)': (minus('NO_mets_mesh_only'), NM, allN.L5, allN.L4),
        'Neuro-oncology with pituitary neoplasms added':
            (pd.DataFrame({'L4': S[('NO_plus_pituitary', 'L4')], 'L5': S[('NO_plus_pituitary', 'L5')]}), NM, allN.L5, allN.L4),
        'Neuromuscular without exclusions':
            (NO, pd.DataFrame({'L4': S[('NM_no_exclusions', 'L4')], 'L5': S[('NM_no_exclusions', 'L5')]}), allN.L5, allN.L4),
    }
    rows, con = [], []
    fmt = lambda r: f"{r['apc']:+.2f} ({r['lo']:.2f} to {r['hi']:.2f})"
    for name, (no, nm, aL5, aL4) in variants.items():
        y = no.index
        rows.append({'analysis': name,
                     'neuro-oncology trial publications': int(no.L5.sum()),
                     'neuro-oncology primary research articles': int(no.L4.sum()),
                     'NO share of neurology trials, APC (95% CI)': fmt(nb_apc(no.L5, y, aL5)),
                     'NO trials per primary article, APC (95% CI)': fmt(nb_apc(no.L5, y, no.L4)),
                     'NO share of neurology research, APC (95% CI)': fmt(nb_apc(no.L4, y, aL4)),
                     'NO absolute trial publications, APC (95% CI)': fmt(nb_apc(no.L5, y)),
                     'Neuromuscular share of neurology trials, APC (95% CI)': fmt(nb_apc(nm.L5, y, aL5))})
        cnt = {f: C[f].L5 for f in FIELDS}; cnt['Neuro-oncology'] = no.L5; cnt['Neuromuscular'] = nm.L5
        l4 = {f: C[f].L4 for f in FIELDS}; l4['Neuro-oncology'] = no.L4; l4['Neuromuscular'] = nm.L4
        for outcome, off in [('share of neurology trials', {f: aL5 for f in FIELDS}), ('trials per primary article', l4)]:
            c = pooled_contrasts(cnt, off)
            c.insert(0, 'outcome', outcome); c.insert(0, 'analysis', name); con.append(c)
    m = S[('NO_mets_union', 'L5')]
    r = nb_apc(m, m.index)
    rows.append({'analysis': 'CNS-metastasis trial publications alone (numerator removed above)',
                 'neuro-oncology trial publications': int(m.sum()),
                 'NO absolute trial publications, APC (95% CI)': fmt(r)})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'table_S5b_definition_sensitivity.csv'), index=False)
    pd.concat(con).round(4).to_csv(os.path.join(OUT, 'table_S5c_definition_sensitivity_contrasts.csv'), index=False)
    print(pd.DataFrame(rows).T.to_string())


if __name__ == '__main__':
    main(sys.argv[1])

"""PubMed counts for the three definitional sensitivity analyses (manuscript section 3.5, items 5-7).

Starts from the frozen L4/L5 search strings in the workbook's Search_Strategy sheet and
  (5) restricts neuro-oncology to records about CNS metastases (removed from the numerator later),
  (6) adds "Pituitary Neoplasms"[majr] to the neuro-oncology definition,
  (7) replaces the neuromuscular definition by "Neuromuscular Diseases"[majr] (no exclusions).
Each year is counted with the manuscript's issue-year rule: count(Y) - count(Y AND Y+1).

Usage: python extra_sensitivity_queries.py NeuroTrials_2000_2025_DRAFT_v2.xlsx
"""
import json, os, sys
import pandas as pd
import pubmed_eutils as eu

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
MET_MESH = '("Central Nervous System Neoplasms/secondary"[mh] OR "Meningeal Carcinomatosis"[mh])'
MET_TEXT = ('("brain metastas*"[tiab] OR "brain metastatic"[tiab] OR "cerebral metastas*"[tiab] OR '
            '"intracranial metastas*"[tiab] OR "leptomeningeal metastas*"[tiab] OR '
            '"leptomeningeal carcinomatosis"[tiab] OR "leptomeningeal disease"[tiab] OR '
            '"spinal cord metastas*"[tiab] OR "CNS metastas*"[tiab] OR '
            '"central nervous system metastas*"[tiab] OR "metastatic brain"[tiab])')
MET_UNION = f'({MET_MESH[1:-1]} OR {MET_TEXT})'


def main(workbook):
    ss = pd.read_excel(workbook, sheet_name='Search_Strategy')
    Q = {(r.subspecialty, r.layer): r.query for r in ss.itertuples()}
    no_core, nm_core = Q[('Neuro-oncology', 'L1')], Q[('Neuromuscular', 'L1')]
    pit_core = no_core[:-1] + ' OR "Pituitary Neoplasms"[majr])'

    def swap(q, old, new):
        assert q.count(old) == 1
        return q.replace(old, new)

    defs = {
        'NO_mets_union': {L: f'({Q[("Neuro-oncology", L)]}) AND {MET_UNION}' for L in ('L4', 'L5')},
        'NO_mets_mesh_only': {L: f'({Q[("Neuro-oncology", L)]}) AND {MET_MESH}' for L in ('L4', 'L5')},
        'NO_plus_pituitary': {L: swap(Q[('Neuro-oncology', L)], no_core, pit_core) for L in ('L4', 'L5')},
        'NM_no_exclusions': {L: swap(Q[('Neuromuscular', L)], nm_core, '("Neuromuscular Diseases"[majr])')
                             for L in ('L4', 'L5')},
    }
    rows = [dict(definition=d, layer=L, year=y, n=eu.issue_year_count(q, y))
            for d, layers in defs.items() for L, q in layers.items() for y in range(2000, 2026)]
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'sensitivity_extra_counts.csv'), index=False)
    json.dump(defs, open(os.path.join(OUT, 'sensitivity_extra_queries.json'), 'w'), indent=1)
    ids = eu.pmids(f'({Q[("Neuro-oncology", "L5")]}) AND {MET_UNION} AND 1999:2026[dp]')
    open(os.path.join(OUT, 'neuro_oncology_trials_cns_metastasis_pmids.txt'), 'w').write('\n'.join(ids) + '\n')
    print('done;', len(ids), 'metastasis trial PMIDs')


if __name__ == '__main__':
    main(sys.argv[1])

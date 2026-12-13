"""PubMed searches used to check the knowledge gap (manuscript section 1.3, Supplementary Appendix C).

Writes outputs/literature_search_log.csv (strategy, date, hits) and
outputs/literature_search_records.csv (PMID, year, journal, title, which searches found it,
and whether the record is cited in the manuscript). Titles were screened by hand.
"""
import datetime, os
import pandas as pd
import pubmed_eutils as eu

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
BIB = ('("Bibliometrics"[mh] OR bibliometric*[tiab] OR scientometric*[tiab] OR "publication trend*"[tiab] '
       'OR "publication output"[tiab] OR "research output"[tiab])')
NO = ('("Brain Neoplasms"[mh] OR "Central Nervous System Neoplasms"[mh] OR "Glioma"[mh] OR neuro-oncolog*[tiab] '
      'OR glioma*[tiab] OR glioblastoma*[tiab] OR "brain tumor*"[tiab] OR "brain tumour*"[tiab])')
NEU = '(neurology[tiab] OR neurolog*[ti] OR "Nervous System Diseases"[majr:noexp] OR "Neurology"[mh])'
SUB = '(subspecialt*[tiab] OR specialt*[tiab])'
TR = '("Clinical Trials as Topic"[mh] OR "clinical trial*"[tiab] OR ClinicalTrials.gov[tiab] OR "trial registr*"[tiab])'
SEARCHES = {
    'S1 Bibliometric studies of neuro-oncology': f'{BIB} AND {NO}',
    'S2 Bibliometric comparisons of neurology subspecialties': f'{BIB} AND {NEU} AND {SUB}',
    'S3 Trial-landscape studies across neurology subspecialties':
        f'{TR} AND {NEU} AND {SUB} AND (landscape[tiab] OR trend*[tiab] OR "cross-sectional"[tiab] OR characteristics[ti]) '
        'AND (ClinicalTrials.gov[tiab] OR registry[tiab] OR registered[tiab] OR PubMed[tiab] OR MEDLINE[tiab])',
    'S4 Bibliometric studies of neurology clinical trials': f'{BIB} AND {NEU} AND {TR}',
    'S5 Registry analyses of neurology or neuro-oncology trials':
        '"ClinicalTrials.gov"[tiab] AND (neurolog*[ti] OR "neuro-oncology"[ti] OR glioma*[ti] OR glioblastoma*[ti] '
        'OR "brain tumor*"[ti] OR "brain tumour*"[ti] OR "neurological"[ti]) AND (characteristic*[ti] OR landscape[ti] '
        'OR trend*[ti] OR analysis[ti] OR registered[ti])',
}
CITED = {'32038995', '33710606', '34332371', '35923217', '36757281', '38312230', '33856477', '42725750',
         '34561269', '31497319', '29518210'}


def main():
    today = datetime.date.today().isoformat()
    log, found = [], {}
    for name, q in SEARCHES.items():
        j = eu.esearch(q, retmax=5000)
        log.append(dict(search=name, query=q, pubmed_translation=j['querytranslation'], hits=int(j['count']), date=today))
        for i in j['idlist']:
            found.setdefault(i, []).append(name.split()[0])
    S = eu.esummary(sorted(found))
    recs = [dict(pmid=i, year=S[i].get('pubdate', '')[:4], journal=S[i].get('source', ''), title=S[i].get('title', ''),
                 searches=';'.join(found[i]), cited_in_manuscript=i in CITED) for i in sorted(found)]
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(log).to_csv(os.path.join(OUT, 'literature_search_log.csv'), index=False)
    pd.DataFrame(recs).sort_values(['year', 'pmid']).to_csv(os.path.join(OUT, 'literature_search_records.csv'), index=False)
    print(pd.DataFrame(log)[['search', 'hits']].to_string(index=False), '\nunique records:', len(recs))


if __name__ == '__main__':
    main()

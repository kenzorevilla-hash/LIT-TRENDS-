"""Minimal cached PubMed E-utilities client (esearch/esummary/efetch), 3 requests/s.
Queries whose terms PubMed ignores or cannot find raise an error instead of returning 0."""
import json, time, hashlib, os, requests
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '.pubmed_cache')
os.makedirs(CACHE, exist_ok=True)
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
_last = [0.0]
def _get(endpoint, params):
    key = hashlib.sha1((endpoint + json.dumps(params, sort_keys=True)).encode()).hexdigest()
    fp = os.path.join(CACHE, key)
    if os.path.exists(fp):
        return open(fp).read()
    params = dict(params, tool='biblio_manuscript_check')
    for attempt in range(6):
        wait = 0.36 - (time.time() - _last[0])
        if wait > 0: time.sleep(wait)
        _last[0] = time.time()
        try:
            r = requests.post(BASE + endpoint, data=params, timeout=60)
            if r.status_code == 200 and 'API rate limit' not in r.text:
                if endpoint.startswith('esearch'):
                    j = json.loads(r.text)
                    if 'ERROR' in j.get('esearchresult', {}) :
                        raise RuntimeError(j['esearchresult']['ERROR'])
                open(fp, 'w').write(r.text)
                return r.text
        except (requests.RequestException, ValueError) as e:
            pass
        time.sleep(2 ** attempt)
    raise RuntimeError('eutils failed: %s %s' % (endpoint, params))

def esearch(term, retmax=0, db='pubmed', **kw):
    p = dict(db=db, term=term, retmax=retmax, retmode='json', **kw)
    j = json.loads(_get('esearch.fcgi', p))['esearchresult']
    el = j.get('errorlist', {}) or {}
    bad = {k: v for k, v in el.items() if v}
    if bad:
        raise ValueError('PubMed did not recognise terms: %s' % bad)
    wl = j.get('warninglist', {}) or {}
    if any(wl.get(k) for k in ('quotedphrasesnotfound', 'phrasesignored')):
        raise ValueError('PubMed warning: %s' % wl)
    return j

def count(term):
    return int(esearch(term)['count'])

def issue_year_count(q, y):
    """Journal-issue-year rule used in the manuscript: count(Y) - count(Y and Y+1)."""
    return count(f'({q}) AND {y}[dp]') - count(f'({q}) AND {y}[dp] AND {y+1}[dp]')

def pmids(term, db='pubmed'):
    j = esearch(term, retmax=9999, db=db)
    if int(j['count']) > 9999: raise ValueError('too many results')
    return j['idlist']

def efetch(ids, db='pubmed', rettype='xml'):
    return _get('efetch.fcgi', dict(db=db, id=','.join(ids), retmode='xml', rettype=rettype))

def esummary(ids, db='pubmed'):
    out = {}
    for i in range(0, len(ids), 200):
        j = json.loads(_get('esummary.fcgi', dict(db=db, id=','.join(ids[i:i+200]), retmode='json')))['result']
        for k in j.get('uids', []): out[k] = j[k]
    return out

def cite(s):
    au = s.get('authors', [])
    a = ', '.join(x['name'] for x in au[:3]) + (', et al' if len(au) > 3 else '')
    doi = next((x['value'] for x in s.get('articleids', []) if x['idtype'] == 'doi'), '')
    return f"{a}. {s.get('title','')} {s.get('source','')}. {s.get('pubdate','')[:4]};{s.get('volume','')}:{s.get('pages','')}. PMID {s['uid']}. doi:{doi}"

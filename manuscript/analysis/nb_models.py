"""NB2 trend models used in the manuscript: single-series APC with Newey-West (lag 2) SEs,
and pooled year x subspecialty contrasts with year-clustered SEs and BH-FDR."""
import numpy as np, pandas as pd, statsmodels.api as sm
import warnings; warnings.filterwarnings("ignore")

def nb_apc(y, years, offset=None, maxlags=2):
    """NB2 regression of counts on calendar year with optional log offset.
    Dispersion by ML; HAC (Newey-West) SEs; start values from Poisson."""
    y = np.asarray(y, float); t = np.asarray(years, float) - 2000
    X = sm.add_constant(t)
    off = None if offset is None else np.log(np.asarray(offset, float))
    pois = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit()
    mod = sm.NegativeBinomial(y, X, loglike_method='nb2', offset=off)
    start = np.append(pois.params, 0.1)
    res = mod.fit(start_params=start, cov_type='HAC', cov_kwds={'maxlags': maxlags}, disp=0, maxiter=500)
    b, se = res.params[1], res.bse[1]
    apc = 100*(np.exp(b)-1); lo = 100*(np.exp(b-1.96*se)-1); hi = 100*(np.exp(b+1.96*se)-1)
    return dict(apc=apc, lo=lo, hi=hi, p=res.pvalues[1], alpha=res.params[-1], converged=res.mle_retvals.get('converged'))

FIELDS = ['Neuro-oncology','Vascular/Stroke','Cognitive/Dementia','Movement Disorders','Neuromuscular']
def pooled_contrasts(counts, offsets, ref='Neuro-oncology'):
    """counts/offsets: dict field -> Series indexed by year. One pooled NB2 model with
    field-specific intercepts and slopes (year x field), reference = ref; SEs clustered by year;
    BH-FDR across the comparisons."""
    from statsmodels.stats.multitest import multipletests
    rows = []
    for f in counts:
        for y in counts[f].index:
            rows.append(dict(field=f, year=y, y=counts[f][y], off=offsets[f][y]))
    d = pd.DataFrame(rows)
    others = [f for f in counts if f != ref]
    X = pd.DataFrame({'const': 1.0, 't': d.year - 2000.0})
    for f in others:
        X['i_' + f] = (d.field == f).astype(float)
        X['s_' + f] = X['i_' + f] * X['t']
    off = np.log(d.off.astype(float))
    pois = sm.GLM(d.y, X, family=sm.families.Poisson(), offset=off).fit()
    mod = sm.NegativeBinomial(d.y.astype(float), X, loglike_method='nb2', offset=off)
    res = mod.fit(start_params=np.append(pois.params.values, 0.1), cov_type='cluster',
                  cov_kwds={'groups': d.year.values}, disp=0, maxiter=1000)
    out = []
    for f in others:
        b = res.params['s_' + f]; se = res.bse['s_' + f]
        out.append(dict(field=f, ratio_pct=100*(np.exp(b)-1), lo=100*(np.exp(b-1.96*se)-1),
                        hi=100*(np.exp(b+1.96*se)-1), p=res.pvalues['s_' + f]))
    out = pd.DataFrame(out)
    out['p_fdr'] = multipletests(out.p, method='fdr_bh')[1]
    return out

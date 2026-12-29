"""OLS/HC3 and nominal-family BY. Caller must enforce branch and donor-axis provenance."""
import numpy as np
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


def fit_hc3(y, x, donor_ids, columns, group_column='case'):
    y = np.asarray(y, dtype=float); x = np.asarray(x, dtype=float)
    if y.ndim != 1 or x.ndim != 2 or x.shape[0] != len(y):
        raise ValueError('Incompatible outcome/design dimensions')
    n, p = x.shape
    if len(donor_ids) != n or len(set(donor_ids)) != n or any(not isinstance(d, str) or not d.strip() for d in donor_ids):
        raise ValueError('One nonempty unique donor ID per row required')
    if len(columns) != p or len(set(columns)) != p or group_column not in columns:
        raise ValueError('Explicit unique design columns and group coefficient required')
    if not np.isfinite(y).all() or not np.isfinite(x).all():
        raise ValueError('Nonfinite input; no automatic row deletion')
    g = columns.index(group_column)
    if set(np.unique(x[:, g])) != {0., 1.} or min(np.sum(x[:, g] == 0), np.sum(x[:, g] == 1)) < 2:
        raise ValueError('Binary case indicator and at least two donors per group required')
    if not np.any(np.all(x == 1., axis=0)):
        raise ValueError('Explicit intercept required')
    if n <= p or np.linalg.matrix_rank(x) != p:
        raise ValueError('Full column rank and positive residual degrees of freedom required')
    result = dict(n=n, n_case=int(x[:, g].sum()), n_control=int(n-x[:, g].sum()), rank=p,
                  df=n-p, estimate=None, se=None, ci_low=None, ci_high=None, p_value=None,
                  reason=None, method='OLS_HC3_t_approximate', alpha=.05)
    if np.ptp(y) == 0:
        return result | {'reason': 'CONSTANT_OUTCOME'}
    fit = sm.OLS(y, x, missing='raise', hasconst=True).fit()
    h = fit.get_influence().hat_matrix_diag
    if np.any(h >= 1-1e-10):
        return result | {'reason': 'UNIT_LEVERAGE'}
    if np.linalg.norm(fit.resid) <= 1e-12 * np.linalg.norm(y-y.mean()):
        return result | {'reason': 'ZERO_NUMERICAL_RESIDUAL_VARIATION'}
    robust = fit.get_robustcov_results(cov_type='HC3', use_t=True)
    low, high = robust.conf_int(alpha=.05)[g]
    values = [robust.params[g], robust.bse[g], low, high, robust.pvalues[g]]
    if not np.isfinite(values).all() or values[1] <= 0 or not 0 <= values[4] <= 1:
        return result | {'reason': 'NONFINITE_OR_DEGENERATE_INFERENCE'}
    if robust.df_resid != n-p or not robust.use_t:
        raise ValueError('Unexpected reference distribution')
    return result | dict(zip(('estimate', 'se', 'ci_low', 'ci_high', 'p_value'), map(float, values)))


def adjust_nominal_family(rows, nominal_keys):
    """Rows use key, p_value, reason; every predeclared family position is mandatory."""
    if not nominal_keys or len(set(nominal_keys)) != len(nominal_keys):
        raise ValueError('Unique nonempty nominal family required')
    keys = [r['key'] for r in rows]
    if len(keys) != len(set(keys)) or set(keys) != set(nominal_keys):
        raise ValueError('Exact nominal family required, including NA positions')
    indexed = {r['key']: r for r in rows}; p = []
    for key in nominal_keys:
        r = indexed[key]; value = r['p_value']
        if value is None:
            if not r.get('reason'):
                raise ValueError('Missing p needs an explicit non-estimability reason')
            p.append(1.)
        else:
            if r.get('reason') or not np.isfinite(value) or not 0 <= value <= 1:
                raise ValueError('Invalid p or inconsistent result reason')
            p.append(value)
    _, q, _, _ = multipletests(p, alpha=.05, method='fdr_by')
    return [indexed[k] | {'q_value': None if indexed[k]['p_value'] is None else float(q[i]),
                         'reject_by_05': None if indexed[k]['p_value'] is None else bool(q[i] <= .05),
                         'family_size': len(nominal_keys)} for i, k in enumerate(nominal_keys)]

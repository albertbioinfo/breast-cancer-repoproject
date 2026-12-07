"""Sample-level group comparisons for pre-specified immune signatures."""

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def compare_signatures(scores: pd.DataFrame, metadata: pd.DataFrame,
                       label: str = 'clinical_subtype', excluded=()):
    """Welch mean differences (TNBC minus ER+) with 95% CIs and BH FDR."""
    common = scores.index.intersection(metadata.index)
    selected = metadata.loc[common, label].isin(['TNBC', 'ER+'])
    selected &= ~common.isin(excluded)
    ids = common[selected]
    groups = metadata.loc[ids, label]
    rows = []
    for name in scores.columns:
        x = scores.loc[ids[groups.eq('TNBC')], name].dropna().to_numpy(float)
        y = scores.loc[ids[groups.eq('ER+')], name].dropna().to_numpy(float)
        if len(x) < 2 or len(y) < 2:
            raise ValueError('Welch comparison needs at least two samples per group')
        vx, vy = x.var(ddof=1)/len(x), y.var(ddof=1)/len(y)
        se = np.sqrt(vx + vy)
        df = (vx+vy)**2 / (vx**2/(len(x)-1) + vy**2/(len(y)-1))
        diff = x.mean()-y.mean()
        critical = stats.t.ppf(0.975, df)
        test = stats.ttest_ind(x, y, equal_var=False)
        rows.append({'signature':name,'n_TNBC':len(x),'n_ER':len(y),
                     'mean_TNBC':x.mean(),'mean_ER':y.mean(),'mean_difference':diff,
                     'ci_lower':diff-critical*se,'ci_upper':diff+critical*se,
                     'welch_df':df,'p_value':test.pvalue})
    result = pd.DataFrame(rows)
    result['q_bh'] = multipletests(result.p_value, method='fdr_bh')[1]
    return result

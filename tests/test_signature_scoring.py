import pandas as pd
import pytest
from breast_cancer_immune_rna.signature_scoring import score_signatures

def test_percentile_score_and_coverage():
    e=pd.DataFrame({'s':[1,2,3]},index=['a','b','c'])
    s,c=score_signatures(e,{'x':['a','c']},min_overlap=1)
    assert s.loc['s','x']==pytest.approx(2/3)
    assert c.iloc[0].coverage==1

def test_reject_missing():
    with pytest.raises(ValueError): score_signatures(pd.DataFrame({'s':[1]},index=['a']),{'x':['x']})

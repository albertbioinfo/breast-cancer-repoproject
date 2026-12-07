import pandas as pd
import pytest
from breast_cancer_immune_rna.data_validation import match_samples

def test_alignment_and_missing():
    c = pd.DataFrame({'b':[1], 'a':[2]})
    m = pd.DataFrame({'sample_id':['a','b'], 'clinical_subtype':['ER+','TNBC']})
    assert list(match_samples(c,m).index) == ['b','a']
    with pytest.raises(ValueError): match_samples(c,m.iloc[:1])

def test_duplicate_ids():
    with pytest.raises(ValueError): match_samples(pd.DataFrame({'x':[1]}),pd.DataFrame({'sample_id':['x','x']}))

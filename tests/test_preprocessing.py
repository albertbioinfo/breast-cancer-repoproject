import numpy as np
import pandas as pd
import pytest
from breast_cancer_immune_rna.preprocessing import log_cpm

def test_fractional_values_are_not_rounded():
    counts=pd.DataFrame({'x':[0.5,1.5],'y':[1.,3.]},index=['a','b'])
    out,keep=log_cpm(counts,min_cpm=0,min_samples=1)
    assert np.isclose(out.loc['a','x'],np.log2(250001))
    assert keep.sum()==2

def test_empty_library():
    with pytest.raises(ValueError): log_cpm(pd.DataFrame({'x':[0]}))

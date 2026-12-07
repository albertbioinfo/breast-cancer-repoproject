import numpy as np
import pandas as pd
from breast_cancer_immune_rna.integration import matched_associations
from breast_cancer_immune_rna.single_cell_analysis import donor_summaries

def test_patient_unit_and_exclusion():
    idx=['a','b','c','d','e','CID3963']
    scores=pd.DataFrame({'T cells':range(6)},index=idx)
    meta=pd.DataFrame({'clinical_subtype':['TNBC']*3+['ER+']*3},index=idx)
    donors=pd.DataFrame({'fraction_T-cells':range(6)},index=idx)
    joined,res=matched_associations(scores,meta,donors,[('T cells','fraction_T-cells')],bootstrap=100)
    assert len(joined)==5 and res.n_patients.iloc[0]==5
    assert np.isclose(res.spearman_rho.iloc[0],1)

def test_composition():
    obs=pd.DataFrame({'orig.ident':['a','a','b'], 'celltype_major':['T-cells','B-cells','T-cells'], 'celltype_minor':['x','x','x'],'T cells':[1,2,3]})
    d=donor_summaries(obs,['T cells'],min_cells=1)
    assert d.loc['a','fraction_T-cells']==0.5
    assert d.loc['b','score_T cells']==3

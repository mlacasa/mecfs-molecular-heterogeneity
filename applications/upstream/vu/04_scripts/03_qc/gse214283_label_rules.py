"""Explicit uncertainty categories; never turn missing doublet/marker data into negative calls."""
import pandas as pd

CORE=['B cells','CD4+ T cells','CD8+ T cells','NK cells','Monocytes']
RATES=['0.03','0.06','0.10']

def boolean(series):
    return series.map({True:True,False:False,'True':True,'False':False}).astype('boolean')

def apply_rules(frame):
    x=frame.copy()
    assert x.cell_key.is_unique
    x['use_category']='AUXILIARY_UNRESOLVED'
    x.loc[x.label_pruned.isin(CORE),'use_category']=x.loc[x.label_pruned.isin(CORE),'label_pruned']
    x.loc[x.label_pruned.eq('T cells'),'use_category']='T_UNRESOLVED'
    x.loc[x.label_pruned.isna(),'use_category']='UNCERTAIN'
    x.loc[~x.qc_provisional,'use_category']='LOW_QC'
    platelets=pd.concat([boolean(x[k]) for k in ['PF4','PPBP']],axis=1)
    x['platelet_signal_flag']=pd.Series(pd.NA,index=x.index,dtype='boolean')
    known=platelets.notna().all(axis=1)
    x.loc[known,'platelet_signal_flag']=platelets.loc[known].all(axis=1)
    calls=pd.concat([boolean(x[f'doublet_flag_{r}']) for r in RATES],axis=1)
    known=calls.notna().all(axis=1)
    for name in ['doublet_union','doublet_intersection']:x[name]=pd.Series(pd.NA,index=x.index,dtype='boolean')
    x.loc[known,'doublet_union']=calls.loc[known].any(axis=1)
    x.loc[known,'doublet_intersection']=calls.loc[known].all(axis=1)
    x['doublet_status']='UNAVAILABLE'
    x.loc[known,'doublet_status']='NO_FLAG_UNVALIDATED'
    x.loc[known & x.doublet_union.fillna(False),'doublet_status']='DISCORDANT_FLAG'
    x.loc[known & x.doublet_intersection.fillna(False),'doublet_status']='CONSISTENT_FLAG'
    x['candidate_core']=x.qc_provisional & x.use_category.isin(CORE)
    return x

def masks(x):
    return {'main':pd.Series(True,index=x.index,dtype='boolean'),
      'without_intersection':~x.doublet_intersection,
      'without_union':~x.doublet_union,
      'without_platelet_signal':~x.platelet_signal_flag,
      'without_MT':~boolean(x.mt_flag),
      'without_union_platelet_MT':~(x.doublet_union|x.platelet_signal_flag|boolean(x.mt_flag))}

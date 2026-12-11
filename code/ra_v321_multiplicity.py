#!/usr/bin/env python3
"""Recompute F1, F2, F3 and F5 BH from nominal P values; F4 is descriptive.
Default: locked aggregate tables. --recomputed: fresh full workflow results only.
"""
from pathlib import Path
import sys
import pandas as pd
from scipy.stats import false_discovery_control as bh
R=Path(__file__).resolve().parent.parent
fresh='--recomputed' in sys.argv
base=R/'RA_final_statistics/tables'; extra=R/'RA_final_statistics_v32/tables'
rv=R/'results/v3'; out=R/'reproduction_v321/tables';out.mkdir(parents=True,exist_ok=True)
def read(locked, regenerated):
    return pd.read_csv(regenerated if fresh else locked)
rows=[]
def add(f,test,p,q=None,global_q=None):
    rows.append(dict(family=f,test=test,nominal_p=p,bh_q_applied=q,bh_global_17genes_sensitivity=global_q))
f1=read(base/'Table3_subtype_meta.csv',rv/'v3_subtype_meta.csv').query('method == "REML_HK"').copy();assert len(f1)==5
for (_,r),q in zip(f1.iterrows(),bh(f1.p)):add('F1',r.analysis.split('|')[-1],r.p,q)
f2=read(base/'Table5b_direct_differences_meta.csv',rv/'v3_diff_meta.csv').query('method == "REML_HK"').copy();assert len(f2)==4
for (_,r),q in zip(f2.iterrows(),bh(f2.p)):add('F2',r.analysis.split('|')[-1],r.p,q)
f3=read(base/'Table4_response_by_unit.csv',rv/'v3_subtype_response.csv')
for u,g in f3.groupby('unit',sort=False):
    assert len(g)==5
    for (_,r),q in zip(g.iterrows(),bh(g.p_welch)):add('F3',f'{u}:{r.marker_set}',r.p_welch,q)
f4=read(base/'TableS5b_HLADRhi_without_MHCII.csv',rv/'v3_HLADRhi_no_MHCII_delta.csv');assert len(f4)==6
for _,r in f4.iterrows():add('F4',f'{r.unit}: CXCL12+IL6 score change',r.p)
f5=read(extra/'TableS15_gene_decomposition_meta_v321.csv',out/'TableS15_gene_decomposition_meta_v321.csv').copy();assert len(f5)==17 and f5.gene.nunique()==17
f5['q_global']=bh(f5.p);f5['q_set']=f5.groupby('marker_set',sort=False)['p'].transform(lambda x:bh(x.to_numpy()))
for _,r in f5.iterrows():add('F5',f'{r.marker_set}:{r.gene}',r.p,r.q_set,r.q_global)
a=pd.DataFrame(rows);assert len(a)==52
a.to_csv(out/'multiplicity_recomputed.csv',index=False)
print(a.groupby('family').size().to_string())

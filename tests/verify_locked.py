from pathlib import Path
import pandas as pd, numpy as np, subprocess, sys
R=Path(__file__).resolve().parent.parent; B=R/'RA_final_statistics/tables'; E=R/'RA_final_statistics_v32/tables'
acc=pd.read_csv(B/'Table1_sample_accounting.csv');assert acc.series.nunique()==5 and len(acc)==6 and acc.independent_patients.sum()==107 and acc.samples_in_analysis.sum()==214
print('PASS: 5 series, 6 units, 107 pairs, 214 samples')
m=pd.read_csv(B/'Table2_meta_primary.csv');a=m[(m.method=='REML_HK') & (m.analysis=='6unit|immune_vs_stromal_composite')].iloc[0]
assert abs(a.estimate+0.4232)<0.0001 and abs(a.p-0.00426)<0.00001
print('PASS: locked primary estimate and P agree with submission lock (not an R refit)')
g=pd.read_csv(E/'TableS14_gene_decomposition_by_unit_v321.csv');assert len(g)==102 and g.gene.nunique()==17 and g.unit.nunique()==6
assert (g[g.unit=='GSE172188'].n_pairs_with_gene==10).all()
assert (g[(g.unit=='GSE198520') & (g.gene=='HLA-DRA')].n_pairs_with_gene==0).all()
assert (g.groupby('gene').n_pairs_with_gene.sum().drop('HLA-DRA')==107).all() and g.groupby('gene').n_pairs_with_gene.sum()['HLA-DRA']==61
print('PASS: 102 unit-gene rows; 17 genes; actual contributing pairs')
r=pd.read_csv(B/'Table4_response_by_unit.csv');assert set(r[r.unit=='GSE24742'].n_responder)=={3} and set(r[r.unit=='GSE24742'].n_nonresponder)=={9} and 'GSE45867_TCZ' not in set(r.unit)
print('PASS: 3/9 rituximab response grouping; TCZ excluded from group comparison')
subprocess.run([sys.executable,str(R/'code/ra_v321_multiplicity.py')],check=True)
l=pd.read_csv(E/'TableS16_multiplicity_audit_v321.csv');l['family']=l.family.str[:2];l=l.set_index(['family','test']).sort_index()
a=pd.read_csv(R/'reproduction_v321/tables/multiplicity_recomputed.csv').set_index(['family','test']).sort_index()
assert l.index.equals(a.index)
for c in ['nominal_p','bh_q_applied','bh_global_17genes_sensitivity']:
    np.testing.assert_allclose(a[c],l[c],rtol=1e-9,atol=1e-12,equal_nan=True)
print('PASS: all 52 multiplicity rows; BH recomputed from locked nominal P values')

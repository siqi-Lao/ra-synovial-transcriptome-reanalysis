from pathlib import Path
import subprocess,shutil,pandas as pd,numpy as np
R=Path(__file__).resolve().parent; O=R/'recomputed_meta';O.mkdir(exist_ok=True)
if not shutil.which('Rscript'):raise SystemExit('Rscript not installed. No meta-analysis was fitted.')
pairs=[('results/v3/v3_meta_input.csv','results/v3/v3_meta_output.csv'),('results/v3/v3_subtype_meta_input.csv','results/v3/v3_subtype_meta_output.csv'),('results/v3/v3_diff_meta_input.csv','results/v3/v3_diff_meta_output.csv'),('results/v32/v32_mhcii_meta_input.csv','results/v32/v32_mhcii_meta_output.csv'),('RA_final_statistics_v32/tables/TableS15a_gene_meta_input_v321.csv','RA_final_statistics_v32/tables/TableS15b_gene_meta_output_v321.csv')]
for inp,locked in pairs:
    dst=O/Path(locked).name
    if dst.exists():dst.unlink()
    subprocess.run(['Rscript',str(R/'code/ra_meta_v3.R'),str(R/inp),str(dst)],check=True)
    a=pd.read_csv(dst).set_index(['analysis','method']).sort_index();b=pd.read_csv(R/locked).set_index(['analysis','method']).sort_index();assert a.index.equals(b.index)
    for c in ['k','estimate','se','ci_lo','ci_hi','p','tau2','I2']:
        np.testing.assert_allclose(a[c],b[c],rtol=1e-5,atol=1e-7,equal_nan=True)
    print('PASS meta refit:',inp)

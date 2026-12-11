"""Run the original analysis in a new private working directory. Requires verified local inputs and R/metafor."""
from pathlib import Path
import subprocess,sys,shutil
R=Path(__file__).resolve().parent
if len(sys.argv)!=2: raise SystemExit('Usage: python run_full.py /path/to/NEW_private_run_directory')
W=Path(sys.argv[1]).resolve()
if W.exists():raise SystemExit('Use a NEW directory to prevent stale-output reuse.')
subprocess.run([sys.executable,str(R/'code/verify_inputs.py')],check=True)
if shutil.which('Rscript') is None:raise SystemExit('Rscript not found; install R and metafor first.')
subprocess.run(['Rscript','-e','stopifnot(requireNamespace("metafor", quietly=TRUE)); print(packageVersion("metafor"))'],check=True)
W.mkdir(parents=True);shutil.copytree(R/'code',W/'code');shutil.copytree(R/'inputs',W/'inputs')
for d in ['data','results/v3','results/v32','figures/v3','figures/v32']:(W/d).mkdir(parents=True,exist_ok=True)
for script,args in [('ra_v3_pipeline.py',[]),('ra_v32_fix_labels_decoupling.py',[]),('ra_v32_a3_repair.py',[]),('ra_v32_b1_mhcii_direct.py',[]),('ra_v321_gene_decomposition.py',[]),('ra_v321_multiplicity.py',['--recomputed']),('ra_v3_figures.py',[]),('ra_v32_figures.py',[]),('RA_Figure5_source.py',[str(W/'reproduction_v321/tables/TableS15_gene_decomposition_meta_v321.csv'),str(W/'figures/generated')])]:
    subprocess.run([sys.executable,str(W/'code'/script),*args],cwd=W,check=True)
print('Full workflow executed. Compare outputs with locked results; execution alone does not establish numerical agreement.')

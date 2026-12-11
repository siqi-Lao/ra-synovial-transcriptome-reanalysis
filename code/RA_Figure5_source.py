"""Draw Figure 5 from the Phase 7 locked gene-level meta-analysis table.
Usage: python code/RA_Figure5_source.py [gene-meta-csv] [output-directory]
No statistical estimates are recalculated.
"""
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

here = Path(__file__).resolve().parent.parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else here/'RA_final_statistics_v32/tables/TableS15_gene_decomposition_meta_v321.csv'
out = Path(sys.argv[2]) if len(sys.argv)>2 else here/'figures/generated'
out.mkdir(parents=True, exist_ok=True)
df = pd.read_csv(source)
order = [
    ('HLA-DRhi/CXCL12', ['CXCL12','HLA-DRA','CD74','IL6']),
    ('CD34/MFAP5', ['CD34','MFAP5','PI16','DPP4']),
    ('PRG4 lining', ['PRG4','CRTAC1','MMP1','MMP3']),
    ('DKK3/COMP', ['COMP','DKK3','FMOD']),
    ('POSTN-associated', ['POSTN','COL1A1']),
]
assert len(df)==17 and df.gene.nunique()==17
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig, ax = plt.subplots(figsize=(10.2, 8.3))
fig.subplots_adjust(left=.28,right=.73,top=.92,bottom=.12)
y=0; rows=[]; groups=[]
for label, genes in order:
    groups.append((label,y))
    y+=1.05
    for gene in genes:
        r=df.loc[df.gene==gene].iloc[0]; rows.append((y,r)); y+=.9
    y+=.38
ax.set_xlim(-1.0,.85); ax.set_ylim(y-.2,-.8)
ax.axvline(0,color='#858585',lw=0.9,ls=(0,(4,3)),zorder=0)
for label, gy in groups:
    ax.text(-.62,gy,label,transform=ax.get_yaxis_transform(),ha='left',va='center',weight='bold',fontsize=11,clip_on=False)
    ax.axhline(gy+.36,color='#d9d9d9',lw=.55,zorder=0)
for gy,r in rows:
    q=float(r.q_bh_global_17genes); v=float(r.estimate); lo=float(r.ci_lo); hi=float(r.ci_hi)
    ax.errorbar(v,gy,xerr=[[v-lo],[hi-v]],fmt='o',color='#202020',markerfacecolor='#202020' if q<.05 else 'white',markeredgecolor='#202020',markersize=5.2,elinewidth=1.05,capsize=2.2,zorder=2)
    gene=r.gene+'*' if r.gene=='HLA-DRA' else r.gene
    ax.text(-.59,gy,gene,transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=10,clip_on=False)
    ax.text(1.04,gy,f'{v:+.3f}',transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=9.5,clip_on=False)
    ax.text(1.40,gy,f'{q:.4f}',transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=9.5,clip_on=False)
ax.text(1.04,-.54,'Estimate',transform=ax.get_yaxis_transform(),ha='left',va='center',weight='bold',fontsize=10)
ax.text(1.40,-.54,'Global q',transform=ax.get_yaxis_transform(),ha='left',va='center',weight='bold',fontsize=10)
ax.set_yticks([]); ax.xaxis.set_major_locator(MultipleLocator(.25)); ax.tick_params(axis='x',length=3)
ax.set_xlabel('Pooled standardised expression change (95% CI)',labelpad=9)
fig.text(.04,.965,'Constituent-gene responses across RA therapies',fontsize=14,weight='bold',ha='left')
fig.text(.04,.047,'Filled circles: post hoc BH q < 0.05 across 17 genes; open circles: q ≥ 0.05.',fontsize=9,ha='left')
fig.text(.04,.023,'* HLA-DRA: five units, 61 pairs; other genes: six units, 107 pairs. REML + Hartung–Knapp.',fontsize=9,ha='left')
for suffix in ['svg','png','pdf']:
    fig.savefig(out/f'RA_Figure5_Gene_Decomposition.{suffix}',dpi=350,facecolor='white')
plt.close(fig)

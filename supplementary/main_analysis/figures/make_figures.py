"""Recreate manuscript Figures 1–3 from the accompanying frozen tables.

Run with Python, numpy, pandas and matplotlib from any working directory.
"""
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import PercentFormatter

HERE=Path(__file__).resolve().parent
TABLES=HERE.parent/'supplementary_tables'
DATA=HERE/'source_data'
DATA.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.top':False,
 'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
 'axes.labelcolor':'#202B36','text.color':'#202B36','axes.edgecolor':'#87929E'})
SC=['HCC','colorectal adenocarcinoma','melanoma']
LABEL=['HCC','Colorectal adenocarcinoma','Melanoma']
BLUE='#306998'; RED='#B44D36'; GRAY='#647586'; LIGHT='#F2F5F8'

def save(fig,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(HERE/f'{name}.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def wilson(k,n):
    p=k/n;z=1.959963984540054
    c=(p+z*z/(2*n))/(1+z*z/n)
    h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return c-h,c+h

def qstr(q):
    if q is None:return '—'
    return f'{q:.2e}' if q<.01 else f'{q:.3f}'

def workflow():
    fig,ax=plt.subplots(figsize=(11,7.1));ax.set(xlim=(0,11),ylim=(0,7.1));ax.axis('off')
    def box(x,y,w,h,title,body,fill=LIGHT):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.10,rounding_size=0.08',
                    facecolor=fill,edgecolor='#A6B3C1',linewidth=.9))
        ax.text(x+w/2,y+h-.25,title,ha='center',va='top',fontweight='bold',fontsize=12)
        ax.text(x+w/2,y+h-.65,body,ha='center',va='top',fontsize=10,linespacing=1.5)
    def arrow(a,b,dash=False):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=13,color=GRAY,
                                    linewidth=1.1,linestyle='--' if dash else '-'))
    box(.2,5.45,2.8,1.25,'Inputs','Candidate genes · Disease keywords\nLiterature · STRING v12.0 PPI')
    box(3.7,5.45,3,1.25,'K-Agent','Knowledge and gene representations\n768-dimensional gene embeddings')
    box(7.4,5.45,3.2,1.25,'Node priority','Knowledge 0.60 + topology 0.40\nSeed selection and core PPI')
    arrow((3.1,6.07),(3.6,6.07));arrow((6.8,6.07),(7.3,6.07))
    box(.2,2.42,10.4,2.33,'DEWR-Agent',
        'GAT refinement → Sparse cosine → Semantic fusion → Edge reweighting\n'
        'GAT: 2 layers · 128 hidden channels/head · 2 heads · 64 output dimensions · 10 epochs\n'
        'Sparse cosine: L2 normalization · threshold 0.60 · top-k 15 · symmetric union\n'
        r'$S_{\rm sem,raw}=0.60S_{\rm prior}+0.40S_{\rm sparse}$'+'\n'+
        r'$W_{\rm raw}=0.45S_{\rm topo}+0.30S_{\rm sem}+0.08S_{\rm intent}+0.10S_{\rm node}+0.07S_{\rm shared}-\Omega$'+'\n'
        'Each raw fusion: 1st/99th-percentile clipping → min–max normalization',fill='#EDF3F8')
    arrow((9,5.35),(9,4.85))
    box(.2,.35,3.2,1.35,'M-Agent','Weighted Leiden · resolution 1.5\nSeed 42 · 2 iterations · size ≥3')
    box(4,.35,3.2,1.35,'E-Agent','Module enrichment and evidence\nFunctional characterization')
    box(7.8,.35,2.8,1.35,'MACP','Optional advisory\nparameter review')
    arrow((1.8,2.32),(1.8,1.8));arrow((3.5,1.02),(3.9,1.02));arrow((7.3,1.02),(7.7,1.02),True)
    arrow((9.2,1.8),(9.2,2.32),True)
    save(fig,'Figure_1_KMAD_framework')

def benchmark():
    d=pd.read_csv(TABLES/'S3_benchmark_counts.tsv',sep='\t')
    stats=pd.read_csv(TABLES/'S3_benchmark_statistics.tsv',sep='\t')
    methods=['K-MAD','PPI-Leiden','Louvain','MCL','ClusterONE','MCODE']
    fig=plt.figure(figsize=(12.3,7.4));gs=fig.add_gridspec(2,3,height_ratios=[1.25,1],hspace=.58,wspace=.4)
    for j,(sc,title) in enumerate(zip(SC,LABEL)):
        ax=fig.add_subplot(gs[0,j]); data=d[d.scenario==sc].set_index('method').loc[methods]
        for i,(m,r) in enumerate(data.iterrows()):
            p=r.supported_pathways/r.significant_pathways;lo,hi=wilson(r.supported_pathways,r.significant_pathways)
            ax.errorbar(p,i,xerr=[[p-lo],[hi-p]],fmt='o',markersize=6,color=RED if m=='K-MAD' else BLUE,capsize=3,lw=1.3)
            ax.text(.535,i,f'{int(r.supported_pathways)}/{int(r.significant_pathways)}',va='center',fontsize=9)
        ax.set(yticks=range(6),yticklabels=methods,xlim=(0,.68),ylim=(5.7,-.8),xticks=[0,.1,.2,.3,.4,.5])
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.set_xlabel('Disease-supported fraction')
        ax.set_title(title,fontweight='bold',pad=14,fontsize=11)
        ax.spines['left'].set_visible(False);ax.spines['bottom'].set_bounds(0,.5);ax.tick_params(axis='y',length=0)
        ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
        if j==0:ax.text(-.36,1.1,'a',transform=ax.transAxes,fontweight='bold',fontsize=16)
    ax=fig.add_subplot(gs[1,:]);base=methods[1:]
    q=np.array([[float(stats[(stats.scenario==s)&(stats.comparator==m)].iloc[0].p_bh) for m in base] for s in SC])
    im=ax.imshow(-np.log10(q),cmap='Blues',vmin=0,vmax=5,aspect='auto')
    ax.set(xticks=range(5),xticklabels=base,yticks=range(3),yticklabels=LABEL)
    for i in range(3):
        for j in range(5):ax.text(j,i,qstr(q[i,j]),ha='center',va='center',color='white' if -np.log10(q[i,j])>2.5 else '#243746',fontsize=11)
    ax.set_title('K-MAD versus baseline · BH-adjusted P',fontsize=11,pad=12)
    ax.text(-.11,1.13,'b',transform=ax.transAxes,fontweight='bold',fontsize=16)
    fig.colorbar(im,ax=ax,fraction=.025,pad=.025,label='−log10(BH-adjusted P)')
    fig.subplots_adjust(left=.16,right=.95,top=.92,bottom=.09)
    save(fig,'Figure_2_benchmark')

def ablation():
    d=pd.read_csv(TABLES/'S4_ablation_counts.tsv',sep='\t'); st=pd.read_csv(TABLES/'S4_ablation_statistics.tsv',sep='\t')
    # Explicit arm_id -> display label.  Never derive the row order from
    # sorted(); a rename would then silently move a label onto another arm's
    # data.  A6 is the no-GAT variant, A7 is the complete framework.
    ARM_DISPLAY=[('A0_baseline','A0  PPI-Leiden'),('A1_node_priority','A1  Node priority'),
                 ('A2_topology_only','A2  Topology only'),('A3_semantic_prior','A3  Semantic prior'),
                 ('A4_topology_semantic','A4  No sparse term'),('A5_semantic_final','A5  Semantic only'),
                 ('A6_full_no_gat','A6  no-GAT'),('A7_full_kmad','A7  Full K-MAD')]
    FULL_ARM='A7_full_kmad'
    ids=[a for a,_ in ARM_DISPLAY];names=[n for _,n in ARM_DISPLAY]
    unknown=set(d.arm.unique())-set(ids)-{'R_asrun'}
    if unknown:raise SystemExit('unmapped arm ids in S4: %s'%sorted(unknown))
    missing=set(ids)-set(d.arm.unique())
    if missing:raise SystemExit('arm ids missing from S4: %s'%sorted(missing))
    # Submitted layout: fraction + Wilson 95% CI + supported/total only.
    # Exact qA/qB values live in Supplementary Table S4 and are deliberately not
    # drawn here, so the regenerated figure matches the submitted Figure 3.
    fig,axes=plt.subplots(3,1,figsize=(12.0,11.4))
    for j,(sc,title) in enumerate(zip(SC,LABEL)):
        ax=axes[j]
        vals=[]
        for arm in ids:
            r=d[(d.scenario==sc)&(d.arm==arm)].iloc[0]
            p=r.supported_pathways/r.significant_pathways
            lo,hi=wilson(r.supported_pathways,r.significant_pathways)
            vals.append((p,lo,hi,int(r.supported_pathways),int(r.significant_pathways)))
        lo_all=min(v[1] for v in vals);hi_all=max(v[2] for v in vals);pad=(hi_all-lo_all)*.16
        ax.set(yticks=range(8),yticklabels=names,ylim=(7.7,-.9),xlim=(lo_all-pad,hi_all+pad))
        ax.set_title(f'{chr(97+j)}   {title}',loc='left',fontweight='bold',fontsize=13,pad=14)
        for i,(p,lo,hi,sup,tot) in enumerate(vals):
            arm=ids[i]
            ax.errorbar(p,i,xerr=[[p-lo],[hi-p]],fmt='o',
                        color=RED if arm==FULL_ARM else BLUE,markersize=6,capsize=3.5,lw=1.3)
            ax.annotate(f'{p:.3f}({sup}/{tot})',(p,i),textcoords='offset points',
                        xytext=(0,9),ha='center',fontsize=9.5)
        ax.set_xlabel('Supported-pathway fraction (Wilson 95% CI)')
        ax.spines['left'].set_visible(False);ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.tick_params(axis='y',length=0);ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
    fig.tight_layout(h_pad=2.6)
    save(fig,'Figure_3_component_ablations')

if __name__=='__main__':
    for name in ['S3_benchmark_counts.tsv','S3_benchmark_statistics.tsv','S4_ablation_counts.tsv','S4_ablation_statistics.tsv','S4_arm_definitions.tsv']:
        shutil.copy2(TABLES/name,DATA/name)
    workflow();benchmark();ablation()
    print('Figures 1–3 saved as PDF, SVG and 300 dpi PNG.')

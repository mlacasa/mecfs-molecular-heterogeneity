"""Render the aggregate supplementary figure in the D138 palette."""
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'logs'/'mplcache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

tab=ROOT/'tables';out=ROOT/'figures'
r=pd.read_csv(tab/'A3_dispersion.csv').set_index(['model','branch','system'])
ci=pd.read_csv(tab/'A3_intervals.csv').set_index(['model','branch','system'])
d=pd.read_csv(tab/'A3_overlap_support.csv').set_index(['model','group'])
smd=pd.read_csv(tab/'A3_balance_SMD.csv')
ink='#203749';gray='#637483';grid='#d7dfe3';ochre='#a55528';teal='#256781';purple='#725c82'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.2,'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':gray,'axes.labelsize':7,'xtick.labelsize':6.6,'ytick.labelsize':6.6,'legend.fontsize':6.2,'axes.linewidth':.65})
fig,axs=plt.subplots(2,2,figsize=(172/25.4,157/25.4))
fig.subplots_adjust(left=.115,right=.965,bottom=.105,top=.916,wspace=.49,hspace=.72)
models=['C0','C1','C2','C4_renal','C4_inflammation']
labels=['C0','C1','C2','C4 renal','C4 CRP']
figlabels=['C1','C2','C4 renal','C4 CRP']
def panel(ax,title):
    ax.set_title(title,loc='left',fontweight='bold',fontsize=8.6,pad=9)
    ax.grid(axis='y',color=grid,lw=.5);ax.set_axisbelow(True)
a,b,c,dax=axs.flat
panel(a,'A   Energy and cofactor dispersion')
for system,col,marker,dj,label in [('Energy',teal,'o',-.13,'Energy'),('Cofactors and Vitamins',ochre,'s',.13,'Cofactors')]:
    for j,m in enumerate(models):
        k=(m,'full_fixed' if m=='C0' else 'residual_fixed',system)
        ratio=r.at[k,'ratio'];lo,hi=ci.loc[k,['low','high']]
        a.errorbar(j+dj,ratio,yerr=[[ratio-lo],[hi-ratio]],fmt=marker,ms=3.1,lw=.8,capsize=2,color=col,label=label if j==0 else None)
a.axhline(1,lw=.75,ls='--',color=gray);a.set(xticks=range(5),xticklabels=labels,ylabel='RMS ratio, ME/CFS / control',ylim=(.45,1.65));a.tick_params(axis='x',labelrotation=24)
a.legend(loc='upper right',ncol=2,frameon=False,handletextpad=.1,columnspacing=.4)
panel(b,'B   Energy share of the fixed trio')
for br,label,marker,col in [('complete_fixed','Unadjusted','o',gray),('residual_fixed','Adjusted, fixed','s',ochre),('residual_refit','Adjusted, refit','^',purple),('overlap_fixed','Weighted','D',teal)]:
    y=[r.at[(m,br,'Energy'),'fixed_three_share'] for m in models[1:]]
    b.plot(range(4),y,marker=marker,lw=.9,ms=3.5,color=col,label=label)
b.axhline(r.at[('C0','full_fixed','Energy'),'fixed_three_share'],color=gray,ls='--',lw=.75)
b.set(xticks=range(4),xticklabels=figlabels,ylabel='Signed share of net contrast (%)',ylim=(67,85));b.tick_params(axis='x',labelrotation=24)
b.legend(loc='upper right',ncols=2,frameon=False,handlelength=1.25,columnspacing=.7,handletextpad=.4)
panel(c,'C   B6 forms within cofactor dispersion')
for fld,label,col,marker in [('pyridoxal_share','Pyridoxal',teal,'o'),('pyridoxate_share','Pyridoxate',ochre,'s')]:
    y=[r.at[(m,'full_fixed' if m=='C0' else 'residual_fixed','Cofactors and Vitamins'),fld] for m in models]
    c.plot(range(5),y,marker=marker,lw=1.0,ms=3.3,color=col,label=label)
b6=[r.at[(m,'full_fixed' if m=='C0' else 'residual_fixed','Vitamin B6 Metabolism'),'ratio'] for m in models]
c.set(xticks=range(5),xticklabels=[l+'\n'+f'{v:.2f}' for l,v in zip(labels,b6)],ylabel='Signed cofactor contribution (%)',xlabel='Model and B6-subfamily RMS ratio',ylim=(4,12))
c.legend(loc='upper left',ncol=2,frameon=False,handlelength=1.1)
panel(dax,'D   Balance and effective N')
offsets={'age':-.21,'female':-.07,'bmi':.07,'creatinine':.21,'crp':.21}
for j,m in enumerate(models[1:]):
    for row in smd[smd.model==m].itertuples():
        x=j+offsets[row.covariate]
        dax.plot([x,x],[abs(row.SMD_before),abs(row.SMD_after)],color=grid,lw=.8)
        lab=j==0 and row.covariate=='age'
        dax.scatter(x,abs(row.SMD_before),s=13,color=ochre,marker='o',label='Unweighted' if lab else None)
        dax.scatter(x,abs(row.SMD_after),s=14,color=teal,marker='x',label='Weighted' if lab else None)
ess=[f"{d.at[(m,'P'),'effective_n']:.0f}/{d.at[(m,'C'),'effective_n']:.0f}" for m in models[1:]]
dax.axhline(.1,color=gray,ls='--',lw=.65)
dax.set(xticks=range(4),xticklabels=[l+'\n'+n for l,n in zip(figlabels,ess)],ylabel='Absolute standardised difference',xlabel='Model and effective N (ME/CFS/control)',ylim=(-.018,.54))
dax.legend(loc='upper right',ncol=2,frameon=False,handlelength=.7,handletextpad=.35,columnspacing=.6)
for ext in ('pdf','svg','png'):fig.savefig(out/('Figure_A3.'+ext),dpi=600,facecolor='white')
fig.savefig(ROOT/'logs'/'A3_preview.png',dpi=125,facecolor='white')
plt.close(fig)

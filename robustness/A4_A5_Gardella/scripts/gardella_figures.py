"""Produce the vector and 600 dpi artwork. draw_a4 accepts three supplied axes."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK='#1e3545'; NEUTRAL='#576e7a'; LIGHT='#d8e1e3'; BLUE='#236c83'; OCHRE='#a65228'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelcolor':INK,
    'text.color':INK,'axes.edgecolor':NEUTRAL,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,
    'svg.fonttype':'none','axes.spines.right':False,'axes.spines.top':False})

def title(ax,txt):
    ax.set_title(txt,loc='left',fontsize=10,fontweight='bold',pad=8)
def legend(ax,**kw):ax.legend(frameon=False,fontsize=8,**kw)
def read(tables,name):
    p=Path(tables)/(name+'.csv')
    return pd.read_csv(p if p.exists() else Path(str(p)+'.gz'))

def draw_a4(fig,axes,tables):
    a,b,c=axes
    q=read(tables,'A4_screen').query("release=='continuous'")
    null=read(tables,'A4_null_draws').query("release=='continuous' and phase=='main'")
    for group,color,label in [('P',OCHRE,'ME/CFS'),('C',BLUE,'Controls')]:
        v=null.query('group==@group').max_abs_r
        a.hist(v,bins=np.linspace(.12,.63,42),density=True,histtype='step',lw=1.7,color=color,label=label)
    a.set(xlabel='Maximum absolute partial rank correlation',ylabel='Null density')
    title(a,'A   Maximum across 53 measures');legend(a)
    targets=['coordinate|metabolic PC1','unit direction|metabolic PC1','unit direction|cellular component PC2']
    patient=q.query("group=='P'").set_index('feature')
    for move,key,col,label,sym in [(-.16,'p_individual',NEUTRAL,'Individual','o'),(0,'p_max_group',OCHRE,'53 measures','s'),
                (.16,'p_max_joint',BLUE,'106 measures','^')]:
        b.scatter(patient.loc[targets,key],np.arange(3)+move,color=col,label=label,s=32,marker=sym)
    b.set(yticks=np.arange(3),yticklabels=['Metabolic PC1, signed','Metabolic PC1, unit','Cellular PC2, unit'],
          xlabel='Empirical probability',xlim=(-.01,.55),ylim=(2.45,-.65))
    b.grid(axis='x',alpha=.18);title(b,'B   Calibrating selected patient associations')
    legend(b,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.23),columnspacing=.8)
    names=patient.index[np.argsort(patient.observed_partial_r.to_numpy())]
    for group,color,label,mark in [('P',OCHRE,'ME/CFS','o'),('C',BLUE,'Controls','x')]:
        sub=q.query('group==@group').set_index('feature').loc[names]
        c.scatter(np.arange(1,54),sub.observed_partial_r,s=14,color=color,label=label,marker=mark)
    c.axhline(0,lw=.8,color=NEUTRAL);c.set(xlabel='All 53 measures ordered by the patient correlation',
                          ylabel='Partial rank correlation',xlim=(-1,55),ylim=(-.39,.35))
    title(c,'C   Complete historical screen');legend(c,loc='upper center',ncol=2)

def draw_a5(fig,axes,tables):
    a,b,c,d=axes
    screen=read(tables,'A4_screen').query("release=='continuous' and feature=='unit direction|metabolic PC1'").set_index('group')
    co=read(tables,'A5_coefficients').query("branch=='rank' and model=='M4' and term=='unit'").set_index('group')
    for i,(g,color,label) in enumerate([('P',OCHRE,'ME/CFS'),('C',BLUE,'Controls')]):
        a.plot([0,1],[screen.loc[g,'observed_partial_r'],co.loc[g,'partial_r']],marker='o',color=color,label=label)
    a.axhline(0,color=NEUTRAL,lw=.7);a.set(xticks=[0,1],xticklabels=['Covariates','+ both radii'],
        ylabel='Unit metabolic PC1 partial correlation',xlim=(-.18,1.18),ylim=(-.43,.05))
    title(a,'A   Conditioning on molecular magnitude');legend(a)
    r=read(tables,'A5_nested_comparisons').query("branch=='rank' and reduced=='M3'").set_index(['group','full'])
    iv=read(tables,'A5_comparison_intervals').query("branch=='rank' and reduced=='M3' and metric=='delta_R2'").set_index(['group','full'])
    for i,(g,color,label) in enumerate([('P',OCHRE,'ME/CFS'),('C',BLUE,'Controls')]):
        for j,model in enumerate(['M4','M5']):
            x=j+(i-.5)*.18;v=r.loc[(g,model),'delta_R2'];lo,hi=iv.loc[(g,model),['q025','q975']]
            b.vlines(x,lo,hi,color=color,lw=2);b.scatter(x,v,color=color,s=30,label=label if j==0 else None)
    b.set(xticks=[0,1],xticklabels=['Unit PC1','Signed PC1'],xlim=(-.4,1.4),ylabel='Increase in fitted rank-scale R²')
    title(b,'B   Increment beyond both radii');legend(b)
    cv=read(tables,'A5_cv_summary').query("scheme=='5fold'").set_index(['group','model'])
    for g,off,color,label in [('P',-.09,OCHRE,'ME/CFS'),('C',.09,BLUE,'Controls')]:
        for j,m in enumerate(['M4','M5','CV2']):
            row=cv.loc[(g,m)]
            c.vlines(j+off,row.min_delta_RMSE,row.max_delta_RMSE,color=color,lw=1.5)
            c.scatter(j+off,row.delta_RMSE_vs_M3,color=color,label=label if j==0 else None)
    c.axhline(0,color=NEUTRAL,lw=.8);c.set(xticks=[0,1,2],xticklabels=['Unit PC1','Signed PC1','Nested choice'],
        ylabel='RMSE change versus radial model',xlim=(-.45,2.45))
    title(c,'C   Held-out prediction by donor');legend(c,loc='upper left')
    s=read(tables,'A5_interactions').query("model=='common'").set_index('omitted_site')
    iv=read(tables,'A5_interaction_intervals').query("model=='common' and metric=='interaction_std_beta'").iloc[0]
    order=['none','ITH','LA','NYC'];d.hlines(0,iv.q025,iv.q975,color=INK,lw=2)
    d.scatter(s.loc[order,'interaction_std_beta'],range(4),color=[INK,NEUTRAL,NEUTRAL,NEUTRAL])
    d.axvline(0,color=NEUTRAL,lw=.8);d.set(yticks=range(4),yticklabels=['All sites','Omit Ithaca','Omit Los Angeles','Omit New York'],
        xlabel='Diagnosis × unit direction coefficient',ylim=(3.45,-.55))
    title(d,'D   Site sensitivity of the interaction')

def run(tables):
    for nm,draw in [('A4_Gardella',draw_a4),('A5_Gardella',draw_a5)]:
        if nm.startswith('A4'):
            fig=plt.figure(figsize=(9.2,6.6),layout='constrained')
            grid=fig.add_gridspec(2,2,height_ratios=[1.02,.96])
            axes=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])]
        else:
            fig,axes=plt.subplots(2,2,figsize=(9.2,6.6),layout='constrained')
            axes=axes.ravel()
        draw(fig,axes,tables)
        for ext in ['pdf','svg','png']:
            fig.savefig(Path(tables)/(nm+'.'+ext),dpi=600,facecolor='white')
        plt.close(fig)

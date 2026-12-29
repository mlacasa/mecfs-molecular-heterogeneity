from pathlib import Path
import argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
def draw_d(ax,tables):
    sets=pd.read_csv(tables/'correlations_summary.csv')
    sel=sets[(sets.branch=='refit_80')&sets.measure.isin(['signed_PC1','unit_PC1'])]
    names=['Signed PC1','Unit PC1'];colors=['#ac6039','#247990']
    for j,group in enumerate(['P','C']):
        usable=sel[(sel.group==group)].set_index('measure').loc[['signed_PC1','unit_PC1']]
        y=np.array([1,0])+.12*(1 if j==0 else -1)
        ax.hlines(y,usable.q5,usable.q95,color=colors[j],lw=1.7)
        ax.scatter(usable.q50,y,c=colors[j],marker=['o','s'][j],s=22,label=['ME/CFS','Controls'][j],zorder=3)
    ax.axvline(0,color='#82969d',lw=.7)
    ax.set(yticks=[1,0],yticklabels=names,xlim=(-.65,.35),ylim=(-.85,1.4),xlabel='Adjusted rank correlation')
    ax.set_title('D   Gardella metabolic direction',loc='left',fontweight='bold',fontsize=10)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7,ncol=2,frameon=False,loc='lower left',bbox_to_anchor=(0,-.01))
    diag=pd.read_csv(tables/'axis_summary.csv').set_index('diagnostic').loc['cosine_PC1']
    ax.text(.975,.91,f"Median loading cosine {diag.q50:.3f}",ha='right',va='top',transform=ax.transAxes,fontsize=7)
    for side in ['top','right','left']:ax.spines[side].set_visible(False)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('tables',type=Path);ap.add_argument('out',type=Path);a=ap.parse_args()
    plt.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42})
    fig,ax=plt.subplots(figsize=(4.8,2.65),layout='constrained');draw_d(ax,a.tables)
    a.out.mkdir(parents=True,exist_ok=True)
    for ext in ('svg','png','pdf'):fig.savefig(a.out/f'A2_Gardella_D.{ext}',dpi=600)

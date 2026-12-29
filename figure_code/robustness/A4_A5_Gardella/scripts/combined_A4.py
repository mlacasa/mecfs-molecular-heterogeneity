"""Combine Gardella A–C and BioMapAI D from aggregate tables only."""
from pathlib import Path
import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from gardella_figures import draw_a4,title,BLUE,OCHRE,NEUTRAL,INK

def make(tables,bio,target):
    fig,axs=plt.subplots(2,2,figsize=(10.5,7.6),layout='constrained')
    a,b,c,d=axs.ravel();draw_a4(fig,[a,b,c],tables)
    fam=pd.read_csv(bio).query("mode=='refit_B2'").sort_values('observed_R')
    assert len(fam)==10 and fam.valid_joint_draws.min()==2000
    labels={'Partially Characterized Molecules':'Partially characterized','Cofactors and Vitamins':'Cofactors and vitamins'}
    for i,(_,row) in enumerate(fam.iterrows()):
        color=BLUE if row.system=='Energy' else OCHRE if row.system=='Cofactors and Vitamins' else NEUTRAL
        d.hlines(i,row.simul95_low,row.simul95_high,color=color,lw=1.6)
        d.scatter(row.observed_R,i,color=color,s=23)
    d.axvline(1,color=INK,lw=.8,ls='--')
    d.set(yticks=np.arange(10),yticklabels=[labels.get(x,x) for x in fam.system],
        xlabel='RMS ratio and simultaneous 95% sensitivity band')
    d.tick_params(axis='y',labelsize=8)
    title(d,'D   Ten metabolite families, refitted bootstrap')
    for ext in ['pdf','svg','png']:
        fig.savefig(target/('A4_selection_calibration.'+ext),dpi=600,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('gardella_tables',type=Path)
    p.add_argument('metabolic_table',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();make(a.gardella_tables,a.metabolic_table,a.output)

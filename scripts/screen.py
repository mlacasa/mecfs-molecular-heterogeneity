"""Create the directional screen and functional correspondence panels."""
from figuras import read,save,plt,np,pd,INK,ENERGY,COFACT
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

def matrix(ax,table,cmap,lo,centre,hi):
    ax.imshow(table,cmap=cmap,norm=TwoSlopeNorm(vmin=lo,vcenter=centre,vmax=hi),aspect='auto')
    ax.set_xticks(range(len(table.columns)),table.columns,fontsize=8)
    ax.set_yticks(range(len(table)),table.index,fontsize=8.5)
    ax.tick_params(length=0)
    ax.xaxis.tick_top()
    for i,row in enumerate(table.values):
        for j,val in enumerate(row):
            ax.text(j,i,f'{val:.2f}',ha='center',va='center',fontsize=8,color=INK)
    for s in ax.spines.values():s.set_visible(False)
def oxygen():
    a=read('peak_axes').query("release=='continuous' and omitted_site=='none'")
    dist=read('peak_distances').query("release=='continuous' and omitted_site=='none'")
    signed=a.query("kind in ['coordinate','unit direction']")
    tab=signed.pivot(index='measure',columns=['group','kind'],values='partial')
    tab=tab.reindex(signed.measure.drop_duplicates())[[('P','coordinate'),('P','unit direction'),('C','coordinate'),('C','unit direction')]]
    tab.columns=['Coord.','Unit','Coord.','Unit']
    fig=plt.figure(figsize=(8.9,6.4),layout='constrained')
    ax,bx=fig.subplots(1,2,gridspec_kw={'width_ratios':[1.05,1]})
    matrix(ax,tab,LinearSegmentedColormap.from_list('peak',['#8dbbc9','#fafafa','#ddb092']),-.4,0,.4)
    ax.axvline(1.5,color='white',lw=3)
    ax.set_title('A   VO₂peak and signed axes\n       ME/CFS               Controls',fontsize=10.5,loc='left',fontweight='bold',pad=22)
    spaces=dist.space.drop_duplicates().tolist()
    for i,s in enumerate(spaces):
        for g,c,off in [('P',COFACT,-.14),('C',ENERGY,.14)]:
            for met,mark in [('Euclidean','o'),('angular','^')]:
                row=dist[(dist.space==s)&(dist.group==g)&(dist.metric==met)].iloc[0]
                bx.scatter(row.rho,i+off+(0 if mark=='o' else .05),marker=mark,edgecolor=c,facecolor=c if mark=='o' else 'white',s=32,zorder=4)
    bx.axvline(0,color='#879196',lw=1);bx.grid(axis='y',alpha=.2);bx.set_yticks(range(len(spaces)),[x.capitalize() for x in spaces],fontsize=8)
    bx.set_ylim(len(spaces)-.45,-.6);bx.set_xlim(-.40,.40);bx.xaxis.set_major_locator(MultipleLocator(.2))
    bx.set_xlabel('Spearman ρ across donor pairs',fontsize=9)
    bx.set_title('B   Do pairs with larger peak differences\n     also lie farther apart?',fontweight='bold',fontsize=10.5,loc='left',pad=22)
    bx.legend(handles=[Line2D([],[],color=COFACT,label='ME/CFS'),Line2D([],[],color=ENERGY,label='Controls'),Line2D([],[],ls='',marker='o',color=INK,label='Distance'),Line2D([],[],ls='',marker='^',markerfacecolor='white',color=INK,label='Angle')],ncol=2,loc='upper center',bbox_to_anchor=(.5,-.095),fontsize=8,frameon=False)
    save(fig,'SFig2_direction_screen')

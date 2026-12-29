"""Editorial plates from D139 and D140 aggregate tables. No subject-level data needed."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
src=Path(__file__).parent
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#cbd6db','text.color':'#203749','axes.labelcolor':'#203749','xtick.color':'#334c58','ytick.color':'#334c58','axes.unicode_minus':True})
ink='#203749';grey='#516776';pale='#edf3f5';rule='#cbd6db';teal='#256781';och='#a55528'
colors=[och,teal];markers=['o','s'];groups=['P','C'];families=['Cofactors and Vitamins','Energy'];labs=['Cofactors and vitamins','Energy metabolites']
def read(n):return pd.read_csv(src/(n+'.csv'))
def row(d,**kw):
 for k,v in kw.items():d=d[d[k]==v]
 assert len(d)==1,kw
 return d.iloc[0]
def page(h,w=7.6):
 global fig
 fig=plt.figure(figsize=(w,h),facecolor='white')
def text(x,y,t,z=9,b=False,c=ink,ha='left',**kw):
 fig.text(x,y,t,fontsize=z,color=c,fontweight='bold' if b else 'normal',ha=ha,va='center',**kw)
def bar(x,y,w,h,c=pale):
 fig.add_artist(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',transform=fig.transFigure,zorder=-2))
def line(x,y,x2,y2,c=rule,lw=.8):
 fig.add_artist(Line2D([x,x2],[y,y2],color=c,lw=lw,transform=fig.transFigure))
def pt(x,y,c,m):
 fig.add_artist(Line2D([x],[y],color=c,ls='',marker=m,ms=5,transform=fig.transFigure))
def title(y,k,s):
 bar(.012,y-.024,.042,.048,ink);text(.033,y,k,10,True,'white','center');text(.068,y,s,10.6,True)
def export(name):
 fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
 plt.close(fig)
def legend(y):
 for x,k in zip([.32,.55],range(2)):
  pt(x,y,colors[k],markers[k]);text(x+.021,y,['ME/CFS','Controls'][k],9,True,colors[k])
def axbox(rect,xlim,ylim,xs,ys,labels,ref):
 ax=fig.add_axes(rect)
 ax.set(xlim=xlim,ylim=ylim,xticks=xs,yticks=ys,yticklabels=labels)
 ax.tick_params(length=0,pad=4,labelsize=8.6)
 ax.axvline(ref,ls=(0,(3,2)),lw=1,c=grey,zorder=-1)
 return ax
# 1. Design and measurement map
page(6.6)
title(.963,'A','BioMapAI   /   How much do people differ within each diagnosis?')
text(.028,.899,'Plasma at baseline',10,True);text(.028,.852,'136 ME/CFS   ·   79 controls',9,False,grey)
text(.028,.808,'955 metabolites in 10 blocks',9,False,grey)
text(.425,.899,'Repeat sampling',10,True);text(.425,.852,'95 / 44 with both metabolic visits',9,False,grey)
text(.425,.808,'93 / 43 also with immune profiles at both visits',9,False,grey)
bar(.018,.673,.966,.095)
text(.036,.737,'Dispersion',9.4,True);text(.036,.699,'RMS ratio within each visit',8.6)
text(.36,.737,'Chemical contributions',9.4,True);text(.36,.699,'Partition the gap in squared RMS',8.6)
text(.728,.737,'Immune similarity',9.4,True);text(.728,.699,'Shared neighbours',8.6)
title(.612,'B','Germain   /   What persists between tests and what changes during exercise?')
text(.027,.551,'60 / 45 with both pre-exercise samples     ·     55 / 42 with all four samples',9.4)
line(.096,.444,.895,.444,grey,1.3)
for j,x in enumerate([.096,.319,.674,.895]):
 pt(x,.444,ink,'o');text(x,.49,['Pre 1','Post 1','Pre 2','Post 2'][j],9,True,ink,'center')
for xx,txt in zip([.207,.497,.784],['CPET 1','Between tests','CPET 2']):text(xx,.402,txt,8.6,True,grey,'center')
bar(.018,.262,.966,.097)
text(.035,.326,'Relative persistence',9.4,True);text(.035,.286,'Own vs other pre-exercise profiles',8.7)
text(.488,.326,'Response alignment',9.4,True);text(.488,.286,'Cosine between the two post-minus-pre vectors',8.7)
title(.207,'C','Complementary RNA analyses   /   What depends on the specimen?')
text(.028,.139,'Vu   ·   30 / 28',9.6,True);text(.028,.096,'Five immune-cell populations',9)
text(.028,.056,'Baseline and 24 h after exercise',9)
text(.492,.139,'Gardella   ·   93 / 75',9.6,True);text(.492,.096,'Plasma cell-free RNA at rest',9)
text(.492,.056,'Peak oxygen uptake available in 63 / 56',9)
export('Figure_1')
bio=read('bio_dispersion');ger=read('ger_dispersion');near=read('ger_persistence');ang=read('ger_alignment');qbi=read('bio_persistence')
def draw(ax,y,r,field,g,digits=3,mult=1,ci=True):
 col=colors[g];v=r[field]*mult
 if ci:ax.plot([r.lo*mult,r.hi*mult],[y]*2,c=col,lw=1.5)
 ax.plot(v,y,marker=markers[g],ms=5.8,color=col)
 ax.text(1.035,y,f'{v:.{digits}f}',transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=8.7,color=col,fontweight='bold')
page(8.05)
def panel4(y,k,s):
 bar(.012,y-.018,.039,.036,ink)
 text(.0315,y,k,9.8,True,'white','center')
 text(.065,y,s,10.5,True)
panel4(.977,'A','Between-person dispersion in BioMapAI   ·   95 patients and 44 controls')
text(.029,.936,'Patient-to-control RMS ratio in the same participants at both visits',9.4)
for j,f in enumerate(families):
 x=.114+j*.493
 text(x+.145,.896,labs[j],9.2,True,ink,'center')
 ax=axbox([x,.800,.285,.081],(.45,1.6),(-.58,1.58),[.5,.75,1,1.25,1.5],[1,0],['Visit 1','Visit 2'],1)
 ax.set_xticklabels(['0.5','0.75','1','1.25','1.5'])
 for tt in [1,2]:
  rr=row(bio,family=f,mode='paired80',time='tp'+str(tt))
  ax.plot([rr.lo,rr.hi],[2-tt]*2,color=grey,lw=1.8)
  ax.plot(rr.R,2-tt,'D',ms=5.7,color=ink)
  ax.text(1.03,2-tt,f'{rr.R:.3f}',transform=ax.get_yaxis_transform(),va='center',weight='bold')
line(.015,.759,.984,.759)
panel4(.728,'B','Relative persistence   ·   Is the same person closer at the second visit?')
for x,k in zip([.311,.548],range(2)):
 pt(x,.686,colors[k],markers[k]);text(x+.021,.686,['ME/CFS','Controls'][k],9,True,colors[k])
for j,t in enumerate(['BioMapAI   ·   95 / 44','Germain   ·   60 / 45']):
 x=.136+j*.48
 text(x+.137,.650,t,9.3,True,ink,'center')
 ax=axbox([x,.535,.277,.100],(0,104),(-.59,1.59),[0,25,50,75,100],[1,0],['Cofactors','Energy'],50)
 for a,f in enumerate(families):
  for g,key in enumerate(groups):
   rr=row(qbi,family=f,group=key) if j==0 else row(near,family=f,group=key,mode='common',sample='paired',time='D2-PRE')
   draw(ax,1-a+.19*(1-2*g),rr,'proximity',g,1,100,False)
text(.5,.488,'Comparisons favouring the donor’s own follow-up (%)',9,False,grey,'center')
line(.015,.462,.984,.462)
panel4(.431,'C','Alignment of responses to two exercise tests in Germain   ·   55 / 42')
ax=axbox([.222,.300,.657,.102],(-1,1.03),(-.6,1.6),[-1,-.5,0,.5,1],[1,0],['Cofactors','Energy'],0)
for a,f in enumerate(families):
 for g,key in enumerate(groups):
  rr=row(ang,family=f,group=key,metric='repeat',trim=0,mode='common')
  draw(ax,1-a+.19*(1-2*g),rr,'median_cos',g)
text(.5,.255,'Median within-person cosine    ·    −1 opposite     0 orthogonal     +1 aligned',8.9,False,grey,'center')
line(.015,.232,.984,.232)
panel4(.201,'D','Response alignment within and between participants in Germain')
ident=read('ger_identity') # S50. Segments join two means, not interval endpoints.
for x,filled,s in [(.236,True,'Same participant'),(.530,False,'Different participants')]:
 for g,c in enumerate(colors):
  fig.add_artist(Line2D([x+.019*g],[.163],mec=c,mfc=c if filled else 'white',ls='',marker=markers[g],ms=5.1,mew=1.25,transform=fig.transFigure))
 text(x+.037,.163,s,8.85,True)
for j,lab in enumerate(labs):
 text(.018,.0996-.0432*j,lab,8.9)
for g,key in enumerate(groups):
 sub=ident[ident.group==key]
 assert len(sub)==2 and sub.n.nunique()==1
 x=.254+g*.385;c=colors[g]
 text(x+.162,.131,['ME/CFS','Controls'][g]+f' (n = {int(sub.n.iloc[0])})',9.2,True,c,'center')
 ax=fig.add_axes([x,.046,.324,.064])
 ax.set(xlim=(0,1),ylim=(-.24,1.24),xticks=[0,.25,.5,.75,1],yticks=[])
 ax.set_xticklabels(['0','0.25','0.5','0.75','1'])
 ax.tick_params(length=0,pad=2,labelsize=8.5)
 ax.axvline(0,color=rule,lw=.8)
 for j,f in enumerate(families):
  rr=row(ident,group=key,family=f)
  y=1-j
  left,right=rr.mean_other,rr.mean_self
  assert 0<left<right<1
  ax.plot([left,right],[y,y],color=c,lw=1.6,zorder=1)
  for v,solid,dx,ha in [(left,False,-5.7,'right'),(right,True,5.7,'left')]:
   ax.plot(v,y,mec=c,marker=markers[g],ms=5.8,mew=1.45,mfc=c if solid else 'white',zorder=3)
   ax.annotate(f'{v:.3f}',(v,y),xytext=(dx,0),textcoords='offset points',ha=ha,va='center',color=c,fontsize=8.7,fontweight='bold' if solid else 'normal',clip_on=False,bbox=dict(facecolor="white",edgecolor="none",pad=.45))
text(.5,.010,'Mean response cosine',8.8,True,grey,'center')
export('Figure_4')
N=read('bio_neighbors');Q=read('bio_quest')
page(6.45)
title(.956,'A','Shared metabolic and immune neighbours in BioMapAI')
text(.023,.895,'Five nearest neighbours per assay, restricted to people with both visits',9.4)
for j,key in enumerate(groups):
 x=.154+j*.48;col=colors[j];ref=row(N,group=key,family='Energy',scope='paired1',mode='block80',k=5)
 text(x+.128,.826,['ME/CFS','Controls'][j]+f'  ·  n = {ref.n}',10,True,col,'center')
 text(x+.128,.776,f'Uniform reference {ref.uniform*100:.2f}%',8.5,False,grey,'center')
 ax=axbox([x,.438,.27,.31],(0,24),(-.75,2.77),[0,5,10,15,20],[2,1,0],['Cofactors','Energy','Combined'],100*ref.uniform)
 for a,f in enumerate(families+['Combined']):
  for t in (1,2):
   rr=row(N,family=f,group=key,mode='block80',scope='paired'+str(t),k=5)
   y=2-a+(.166 if t==1 else -.166)
   ax.plot([rr.lo_null*100,rr.hi_null*100],[y,y],color='#c4cfd5',lw=3,zorder=0)
   ax.plot(rr.overlap*100,y,ms=6,marker=markers[j],markeredgewidth=1.4,mec=col,mfc='white' if t==1 else col)
   ax.text(1.03,y,f'{rr.overlap*100:.1f}',va='center',transform=ax.get_yaxis_transform(),color=col,fontsize=8.7,fontweight='bold' if t==2 else 'normal')
text(.5,.364,'Shared memberships (%)     ·     Open = visit 1     Filled = visit 2',9,True,ink,'center')
text(.5,.313,'Grey segments show the middle 95% of overlaps after permuting donor identities.',8.6,False,grey,'center')
line(.015,.268,.984,.268)
title(.223,'B','Cofactors and the Quest inflammation panel   ·   correlation of radii')
ax=axbox([.239,.071,.615,.114],(-1,1),(-.63,1.65),[-1,-.5,0,.5,1],[1,0],['ME/CFS (94)','Controls (44)'],0)
for j,key in enumerate(groups):
 for t,name in enumerate(['baseline_radius','followup_radius']):
  rr=row(Q,group=key,system_a='system/'+families[0],visit=name)
  y=1-j+.185*(1-2*t)
  ax.plot(rr.rho,y,ms=6,marker=markers[j],mec=colors[j],mfc='white' if t==0 else colors[j],mew=1.4)
  ax.text(1.03,y,f'{rr.rho:+.3f}'.replace('-','−'),transform=ax.get_yaxis_transform(),va='center',color=colors[j],fontsize=8.7,weight='normal' if t==0 else 'bold')
text(.5,.015,'Spearman correlation with distance from the baseline control centre',8.6,False,grey,'center')
export('Figure_5')
# Standalone graphical abstract
page(4.5,10.9)
text(.022,.929,'Metabolic profiles in ME/CFS across visits and exercise challenges',16,True)
line(.022,.863,.978,.863,ink,1.2)
for j,x in enumerate([.022,.348,.674]):
 text(x,.792,['Dispersion across people','Two exercise tests','Metabolic–immune overlap'][j],11,True)
 text(x,.727,['BioMapAI   ·   95 patients / 44 controls','Germain   ·   55 patients / 42 controls','BioMapAI   ·   93 patients'][j],9.2,False,grey)
 text(x,.617,['Patient / control dispersion','Median response cosine','Shared neighbours (%)'][j],10.3,True,teal)
for j in range(2):
 line(.333+j*.326,.30,.333+j*.326,.817)
for j,f in enumerate(families):
 y=.485-j*.124
 text(.022,y,['Cofactors','Energy'][j],10.5,True)
 v=[row(bio,family=f,mode='paired80',time='tp'+str(t)).R for t in [1,2]]
 text(.307,y,f'{v[0]:.2f}  →  {v[1]:.2f}',12,True,ink,'right')
 text(.348,y,['Cofactors','Energy'][j],10.5,True)
 cc=[row(ang,family=f,group=g,metric='repeat',trim=0,mode='common').median_cos for g in groups]
 text(.632,y,f'{cc[0]:.2f}  /  {cc[1]:.2f}',12,True,ink,'right')
 ov=row(N,family=f,group='P',mode='block80',scope='paired2',k=5)
 before=row(N,family=f,group='P',mode='block80',scope='paired1',k=5)
 text(.674,y,['Cofactors','Energy'][j],10.5,True)
 text(.97,y,f'{before.overlap*100:.1f} → {ov.overlap*100:.1f}',12,True,ink,'right')
for j,x in enumerate([.022,.348,.674]):text(x,.257,['Visit 1  →  visit 2','Patients  /  controls','Visit 1 → visit 2    ·    Expected '+f'{ov.uniform*100:.1f}%'][j],9.3,False,grey)
bar(.022,.045,.956,.14)
text(.5,.116,'In both studies, cofactor profiles showed greater within-person persistence than energy profiles.',10.6,True,ink,'center')
export('Graphical_Abstract')


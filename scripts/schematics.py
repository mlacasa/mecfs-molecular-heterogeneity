"""Adapted from the author-supplied D138 schematics. Original file hashes are recorded in the provenance table."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from pathlib import Path
O=Path(__file__).resolve().parents[1]/'outputs'/'figures'; ink='#172F40'; muted='#526574'; pale='#F2F5F7'; edge='#D5DEE4'; blue='#a65228'; bluebg='#faf1eb'; ochre='#236c83'; ochrebg='#edf5f7'; teal='#146B65'; tealbg='#EAF5F2'
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
def base(title,sub):
    f=plt.figure(figsize=(14,8.6),facecolor='white'); a=f.add_axes([0,0,1,1]); a.set_xlim(0,1400); a.set_ylim(860,0); a.axis('off');
    a.add_patch(Rectangle((0,0),1400,9,color=teal)); t(a,52,52,title,24,bold=True); t(a,52,95,sub,11.5,col=muted); return f,a
def t(a,x,y,s,size=12,col=ink,bold=False,ha='left',va='center'):
    return a.text(x,y,s,fontsize=size,color=col,fontweight='bold' if bold else 'normal',ha=ha,va=va,linespacing=1.35)
def b(a,x,y,w,h,fc='white',ec=edge,r=11,lw=1):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',facecolor=fc,edgecolor=ec,linewidth=lw))
def line(a,x1,y1,x2,y2,col=edge,lw=1): a.plot([x1,x2],[y1,y2],color=col,lw=lw,solid_capstyle='round')
def arrow(a,x1,y1,x2,y2,col=muted,dash=False,style='-|>'):
    a.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle=style,mutation_scale=13,color=col,linewidth=1.3,linestyle='--' if dash else '-',shrinkA=1,shrinkB=1))
def sect(a,x,y,label,txt):
    t(a,x,y,label,11,col=teal,bold=True); t(a,x+32,y,txt,14,bold=True)
def save(f,name):
    f.savefig(O/(name+'.jpg'),dpi=300,pil_kwargs={'quality':96,'subsampling':0},facecolor='white'); f.savefig(O/(name+'.svg'),facecolor='white'); f.savefig(O/(name+'.pdf'),facecolor='white'); f.savefig(O/(name+'.png'),dpi=300,facecolor='white'); plt.close(f)
f,a=base('Biochemical context of contrasting metabolic dispersion','Interpretive schematic  |  Observed plasma profiles and established biochemical relationships')
sect(a,52,142,'A','Energy intermediates'); sect(a,708,142,'B','Cofactor metabolism')
# left panel
b(a,52,173,625,462,ochrebg,ec='#bdd6dd'); t(a,74,201,'Energy intermediates in the TCA cycle',15,col=ochre,bold=True); t(a,74,232,'Highlighted compounds contribute to the narrower patient distribution.',10.8,col=muted)
# clear TCA sequence in two rows; other reactions grey context
nodes=[(75,269,'Citrate'),(249,269,'Isocitrate'),(423,269,'α-Ketoglutarate'),(423,350,'Succinyl-CoA'),(423,442,'Succinate'),(249,442,'Fumarate'),(75,442,'Malate'),(75,350,'Oxaloacetate')]
for x,y,n in nodes:
    hi=n in ('Succinate','Fumarate','Malate'); b(a,x,y,153,62 if hi else 45,'white',ec=ochre if hi else '#C6BCAF',r=7,lw=1.4 if hi else 1); t(a,x+76.5,y+20,n,10.7,bold=hi,ha='center');

for coords in [(228,291,249,291),(402,291,423,291),(499,314,499,350),(499,395,499,442),(423,467,402,467),(249,467,228,467),(151,442,151,395),(151,350,151,314)]: arrow(a,*coords,col='#748088')
t(a,74,539,'Three successive intermediates carry most of the contrast.',12,col=ochre,bold=True); t(a,74,580,'Absolute concentrations and tracer studies would help',10.5,col=muted); t(a,74,603,'distinguish pool size from reaction rate.',10.5,col=muted)
# right panel
b(a,708,173,640,462,bluebg,ec='#B9D7E8'); t(a,730,201,'Cofactors and circulating B6 species',15,col=blue,bold=True); t(a,730,232,'Measurements in plasma and possible influences on their variation',10.8,col=muted)
b(a,730,263,596,176,'white',ec='#e2cdbf'); t(a,749,284,'Two measured B6-related analytes',13,col=blue,bold=True); t(a,749,306,'A precursor and its catabolite',10.3,col=muted)
b(a,750,330,151,48,bluebg,ec=blue,r=7); t(a,825.5,354,'Pyridoxal',12,col=blue,bold=True,ha='center'); b(a,960,330,175,48,bluebg,ec=blue,r=7); t(a,1047.5,354,'4-Pyridoxic acid',11.5,col=blue,bold=True,ha='center'); arrow(a,901,354,960,354,col=muted); t(a,930,322,'catabolism',8.5,col=muted,ha='center');
b(a,750,390,151,32,'white',ec='#A7B4BC',r=6); t(a,825.5,406,'PLP (unmeasured)',10.1,col=muted,bold=True,ha='center'); arrow(a,825,378,825,390,col=muted); t(a,918,406,'Active coenzyme for aminotransferases',10.1,col=muted)
t(a,1160,347,'Renal',10,col=muted); t(a,1160,362,'clearance',10,col=muted); arrow(a,1135,354,1155,354,col=muted)
b(a,730,455,596,76,'white',ec='#e2cdbf'); t(a,749,476,'Pantothenate and CoA metabolism',12.7,col=blue,bold=True); t(a,749,507,'Measured: pantothenate and pantoate',10.5,col=blue); t(a,1049,507,'CoA: context only',10.1,col=muted)
t(a,730,558,'Alternative contributors to cofactor variation',11.5,bold=True); t(a,730,583,'Diet / supplements  •  inflammation  •  renal clearance',10.5,col=muted); t(a,730,605,'Microbiome and medication may also influence profiles.',10.5,col=muted)
# lower interpretation box
b(a,52,656,1296,125,tealbg,ec='#B9D8D0'); t(a,74,681,'C  |  Established biochemical link',13,col=teal,bold=True); t(a,74,711,'Malate–aspartate shuttle transfers reducing equivalents;',11.5,bold=True); t(a,74,735,'GOT1/GOT2 require PLP for transamination.',11.5); line(a,680,678,680,758,col='#B9D8D0'); t(a,705,681,'Prospective physiological hypothesis',13,col=teal,bold=True); t(a,705,711,'Do cofactor profiles relate to distinct metabolic responses',11.5,bold=True); t(a,705,735,'during exertion and recovery in the same individuals?',11.5)
t(a,52,808,'Blue: energy intermediates. Ochre: cofactors. Highlighted TCA nodes contribute to the dispersion contrast. Arrows show known reactions.',9.1,col=muted); t(a,52,833,'136 ME/CFS, 79 controls. Plasma relative intensities; PLP, enzyme activity, intracellular redox state and metabolic flux were not measured.',9.1,col=muted)
save(f,'Fig6_biochemistry')

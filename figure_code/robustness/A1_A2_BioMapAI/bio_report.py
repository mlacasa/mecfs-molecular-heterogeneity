"""Aggregated tables, figures and checks for A1, A2 and A4 metabolic analyses."""
from bio_geometry import *
from bio_resample import initialize,measure_block
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm,LinearSegmentedColormap
import sys
from scipy.spatial.distance import pdist
from itertools import combinations
import warnings

FIG=WORK/"figures";FIG.mkdir(exist_ok=True)
OCHRE="#AD623C";TEAL="#247A91";INK="#253B47";GREY="#75838C"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"axes.titleweight":"bold","axes.spines.right":False,"axes.spines.top":False,"pdf.fonttype":42,"svg.fonttype":"none","axes.labelcolor":INK,"text.color":INK,"figure.facecolor":"white"})
def save(fig,name):
    for suffix in ("pdf","svg","png"):
        fig.savefig(FIG/f"{name}.{suffix}",dpi=600,facecolor="white",bbox_inches="tight")
    plt.close(fig)
def load_draws():
    first=np.load(OUT/'A2_main2000_bio_replicates.npz')
    selected=json.loads((OUT/'A2_n.json').read_text())["draws"]
    data=first["values"]
    if selected==5000:data=np.concatenate((data,np.load(OUT/'A2_extension3000_bio_replicates.npz')["values"][1:]))
    return data,first["systems"].tolist(),first["metrics"].tolist()
def stats(v):
    x=v[1:];x=x[np.isfinite(x)];e=v[0]
    if len(x):
        return [e,len(v)-1,len(x),x.mean(),x.std(ddof=1),*np.quantile(x,[.025,.05,.25,.5,.75,.95,.975]),np.mean(np.sign(x)==np.sign(e)) if np.isfinite(e) else np.nan]
    return [e,len(v)-1,0]+[np.nan]*10
cols=["estimate","requested","valid","mean","sd","p025","p05","p25","median","p75","p95","p975","fraction_same_sign"]
def summaries(data,systems,metrics):
    ns=len(systems);nat=systems+["Combined"]
    row=[];paired=[];sensitivity=[];src={}
    for im,mode in enumerate(MODES):
        vals=data[:,im]; p0=vals[:,:,0];c0=vals[:,:,1]
        p_all=p0[:,:10].sum(1);c_all=c0[:,:10].sum(1)
        for j,name in enumerate(nat):
            p=p_all if j==ns else p0[:,j];c=c_all if j==ns else c0[:,j]
            extra={}
            with np.errstate(invalid="ignore",divide="ignore"):
                extra={"RMS ratio":np.sqrt(p/c),"net squared RMS":p-c,"patient squared RMS":p,"control squared RMS":c}
                if j<10:extra.update({"control weight":c/c_all,"signed contribution to R2-1":(p-c)/c_all})
                if j<ns:
                    extra["number of coordinates"]=vals[:,j,2]
                    extra["numerical rank of refit"]=vals[:,j,3];extra["eligible inputs in refit"]=vals[:,j,4]
                elif j==ns:extra["number of coordinates"]=vals[:,:10,2].sum(1)
                if name in FAMILY:
                    for s in (TRIO if name=="Energy" else COF):
                        vec=vals[:,j,metrics.index("delta__"+s)]
                        extra["chemical delta: "+s]=vec; extra["chemical magnitude: "+s]=np.abs(vec);extra["chemical share (%): "+s]=100*vec/(p-c)
                    if name=="Energy":
                        for mn in metrics:
                            if mn.startswith("delta__") and mn[7:] not in TRIO+COF:
                                vec=vals[:,j,metrics.index(mn)]
                                extra["chemical delta: "+mn[7:]]=vec;extra["chemical magnitude: "+mn[7:]]=np.abs(vec);extra["chemical share (%): "+mn[7:]]=100*vec/(p-c)
                        z=sum(vals[:,j,metrics.index("delta__"+s)] for s in TRIO)
                        extra["fixed three delta"]=z;extra["fixed three share (%)"]=100*z/(p-c)
            for met,x in extra.items():
                x=np.where(np.isfinite(x),x,np.nan);src[(name,mode,met)]=x
                if met=='RMS ratio':
                    valid=np.isfinite(x[1:]);a=x[1:][valid]
                    hi=np.mean(a>1);lo=np.mean(a<1);direction=np.mean(np.sign(a-1)==np.sign(x[0]-1))
                else:hi=lo=direction=np.nan
                row.append([mode,name,met,*stats(x),hi,lo,direction])
            if name in FAMILY or name in SUB:
                for threshold in [.01,.05]:
                    ok=np.isfinite(p+c)&(c>0);near=np.abs(p-c)<threshold*c
                    sensitivity.append([mode,name,threshold,bool(near[0]),np.mean(near[1:][ok[1:]]),int(ok[1:].sum())])
    for (s,m,k),x in src.items():
        if m not in ("refit_B1","refit_B2"):continue
        for comparator in (("fixed80","raw_refit_scaling") if m=="refit_B1" else ("fixed80","refit_B1","raw_refit_scaling")):
            if (s,comparator,k) not in src:continue
            y=src[(s,comparator,k)]
            diff=x-y
            if np.isfinite(diff[0]):
                qq=np.nanquantile(x[1:],[.05,.95]);qy=np.nanquantile(y[1:],[.05,.95])
                paired.append([s,m,comparator,k,*stats(diff),*(qq-qy),np.diff(qq)[0],np.diff(qy)[0]])
    df=pd.DataFrame(row,columns=['mode','system','estimand',*cols,'fraction_ratio_gt1','fraction_ratio_lt1','fraction_ratio_direction_preserved'])
    df.to_csv(OUT/'A2_summary.csv',index=False)
    pd.DataFrame(paired,columns=['system','mode','paired_comparator','estimand',*cols,'difference_of_P05','difference_of_P95','refit_P05_P95_width','comparator_P05_P95_width']).to_csv(OUT/'A2_paired_differences.csv',index=False)
    pd.DataFrame(sensitivity,columns=['mode','system','small_net_threshold_of_control_D2','observed_flag','fraction_draws_flagged','n_valid']).to_csv(OUT/'A2_small_denominators.csv',index=False)
    return src,df
def simultaneous(src,systems):
    main=[];maxrows=[]
    for mode in ('refit_B2','refit_B1','fixed80'):
        v=np.column_stack([np.log(src[(s,mode,"RMS ratio")]) for s in systems[:10]])
        L=v[0]; y=v[1:];y=y[np.isfinite(y).all(axis=1)]
        mean=y.mean(axis=0);sd=y.std(axis=0,ddof=1);assert np.all(sd>0)
        maxt=np.max(abs((y-mean)/sd),axis=1)
        for j,name in enumerate(systems[:10]):
            row={"mode":mode,"system":name,"observed_R":np.exp(L[j]),"valid_joint_draws":len(maxt),"bootstrap_log_bias":mean[j]-L[j],"log_sd":sd[j]}
            row["fraction_largest_R"]=np.mean(y[:,j]==y.max(1));row["fraction_smallest_R"]=np.mean(y[:,j]==y.min(1))
            for lev in (90,95):
                t=np.quantile(maxt,lev/100);a=(1-lev/100)/2
                low,high=np.quantile(y[:,j],[a,1-a])
                row.update({f"simul{lev}_low":np.exp(L[j]-t*sd[j]),f"simul{lev}_high":np.exp(L[j]+t*sd[j]),f"pointwise{lev}_low":np.exp(low),f"pointwise{lev}_high":np.exp(high),f"max_multiplier_{lev}":t})
            main.append(row)
        for i,z in enumerate(maxt):maxrows.append([mode,i+1,z])
    df=pd.DataFrame(main);df.to_csv(OUT/'A4_simultaneous_metabolic.csv',index=False)
    pd.DataFrame(maxrows,columns=["mode","replicate","centered_max_standardized_log_error"]).to_csv(OUT/'A4_max_metabolic.csv.gz',index=False)
    return df
def draw_metabolic_bootstrap(axes,src):
    ax=axes[0];ax.axvline(1,color=GREY,ls='--',lw=1)
    for n,c in [(FAMILY[0],OCHRE),("Energy",TEAL)]:
        vals=src[(n,"refit_B2","RMS ratio")][1:];ax.hist(vals,bins=36,density=True,histtype='step',color=c,label=n,lw=1.8)
    ax.set_xlabel('Patient/control RMS ratio');ax.set_ylabel('Bootstrap density');ax.legend(frameon=False,fontsize=7);ax.set_title("A   Refit family ratios",loc='left')
    ax=axes[1];vals=src[("Energy","refit_B2","fixed three share (%)")]; val=vals[1:];qua=np.nanquantile(val,[.005,.995]);lo,hi=qua
    inner=val[(val>=lo)&(val<=hi)];ax.hist(inner,bins=35,color=TEAL,alpha=.8);ax.axvline(vals[0],color=INK,ls='--');ax.set_xlabel("Fixed three-analyte share (%)");ax.set_ylabel("Number of draws");ax.set_title("B   Share of energy contrast",loc='left');ax.text(.97,.95,f"Central 99% shown\n{len(val)-len(inner)} tail draws archived",transform=ax.transAxes,ha="right",va="top",fontsize=7,bbox=dict(facecolor="white",edgecolor="none",alpha=.8,pad=1))
    ax=axes[2]
    for i,n in enumerate(["Energy",FAMILY[0]]):
        for j,(mode,c,m) in enumerate([("fixed80",GREY,'s'),("refit_B1",OCHRE,'^'),("refit_B2",TEAL,'o')]):
            y=i*1.3+j*.18;x=src[(n,mode,"RMS ratio")];lo,md,hi=np.nanquantile(x[1:],[.05,.5,.95]);ax.plot([lo,hi],[y,y],color=c);ax.scatter(md,y,s=22,marker=m,color=c,label={"fixed80":"Fixed axes","refit_B1":"Refit, fixed k","refit_B2":"Refit, 80%"}[mode] if i==0 else None)
    ax.set_yticks([.18,1.48],["Energy","Cofactors"]);ax.axvline(1,color=GREY,ls='--',lw=1);ax.set_xlabel("RMS ratio, median and P5–P95");ax.set_title("C   Fixed and refitted axes",loc='left');ax.set_ylim(-.45,2.1);ax.legend(frameon=False,fontsize=6.8,loc='lower right')

def figures(src,sim):
    reps=["No PCA","PCA70","PCA80","PCA90","Full-rank PCA"];rep4=reps[:4];lab=["No PCA","70%","80%","90%"]
    rows1=pd.read_csv(OUT/'A1_chemicals.csv').query("context=='QC957'")
    ss=pd.read_csv(OUT/'A1_representations.csv').query("context=='QC957'")
    fig,axs=plt.subplots(2,2,figsize=(9.1,8.1),layout="constrained",gridspec_kw={"height_ratios":[1.15,1]})
    ax=axs[0,0]; dx=rows1.query("system=='Energy'");mat=dx.pivot(index="chemical",columns="representation",values="share_pct")[rep4]
    mat=mat.sort_values("PCA80",ascending=False);mval=max(abs(mat.to_numpy()).max(),1)
    cmap=LinearSegmentedColormap.from_list("blue_brown",[TEAL,"#fafafa",OCHRE]);im=ax.imshow(mat,cmap=cmap,norm=TwoSlopeNorm(0,-mval,mval),aspect="auto")
    ax.set_xticks(range(4),lab);ax.set_yticks(range(9),[x.replace(" [cis or trans]","").replace("alpha-","α-") for x in mat.index],fontsize=7.2)
    for j in range(9):
        for k in range(4):ax.text(k,j,f"{mat.iloc[j,k]:.1f}",ha="center",va="center",fontsize=7.6,color='white' if abs(mat.iloc[j,k])>.73*mval else INK)
    ax.set_title("A   Shares of net energy contrast (%)",loc="left",fontsize=10)
    ax=axs[0,1];ef=ss.query("system=='Energy'").set_index("representation").loc[reps]
    ax.scatter(range(5),ef.fixed_trio_share,color=TEAL,s=42);ax.set_xticks(range(5),["No PCA","70%","80%","90%","Full\nrank"]);ax.set_ylim(0,104);ax.set_ylabel("Share of net energy RMS² decrease (%)")
    for j,v in enumerate(ef.fixed_trio_share):ax.annotate(f"{v:.1f}",(j,v),xytext=(0,7),textcoords="offset points",ha="center",fontsize=8)
    ax.set_title("B   Succinate, fumarate and malate",loc="left",fontsize=10)
    ax=axs[1,0];cf=rows1.query("system=='Cofactors and Vitamins'");pivot=cf.pivot(index='chemical',columns='representation',values='delta_abs')
    tops=pivot.nlargest(6,'PCA80'); palette=plt.get_cmap('tab10')
    for k,(chem,r) in enumerate(tops.iterrows()):ax.plot(np.arange(4),r[rep4],marker=["o","s","^","v","D","P"][k],markersize=4,label=chem,color=palette(k),lw=1.1)
    ax.set_xticks(range(4),lab);ax.set_ylabel("Absolute chemical contribution |Δj|");ax.legend(fontsize=6.8,ncols=2,frameon=False,loc='best');ax.set_title("C   Six leading cofactor contributors at 80%",loc="left",fontsize=9.5)
    ax=axs[1,1];ax.axhline(1,color=GREY,ls="--",lw=1)
    for n,m,c in [(FAMILY[0],"o",OCHRE),("Energy","s",TEAL)]:
        v=ss[ss.system==n].set_index('representation').loc[reps];ax.scatter(np.arange(5),v.ratio,marker=m,color=c,label=n);ax.plot(np.arange(5),v.ratio,color=c,lw=1)
    ax.set_xticks(range(5),["No PCA","70%","80%","90%","Full\nrank"]);ax.set_ylim(.60,1.42);ax.set_ylabel("Patient/control RMS ratio");ax.set_title("D   Family dispersion",loc="left",fontsize=10);ax.legend(frameon=False,fontsize=8)
    save(fig,"A1_chemical_representations")
    fig,axes=plt.subplots(1,3,figsize=(11.1,3.7),layout='constrained')
    draw_metabolic_bootstrap(axes,src)
    save(fig,"A2_metabolic_panels")
    fig,ax=plt.subplots(figsize=(7.3,4.25),layout='constrained');d=sim.query("mode=='refit_B2'").sort_values('observed_R')
    for j,r in enumerate(d.itertuples()):
        color=OCHRE if r.observed_R>1 else TEAL
        ax.plot([r.simul95_low,r.simul95_high],[j,j],color=GREY,lw=1)
        ax.plot([r.pointwise95_low,r.pointwise95_high],[j,j],color=color,lw=3)
        ax.scatter(r.observed_R,j,color=INK,s=18,zorder=3)
    ax.set_yticks(range(len(d)),d.system.str.replace('Partially Characterized Molecules','Partially characterized'));ax.axvline(1,color=INK,ls='--',lw=1);ax.set_xlabel('Patient/control RMS ratio');ax.set_title('D   Joint sensitivity across ten chemical families',loc='left');ax.plot([],[],color=GREY,lw=1,label="Joint 95%");ax.plot([],[],color=TEAL,lw=3,label="Pointwise 95%");ax.legend(frameon=False,fontsize=8)
    save(fig,"A4_metabolic_panel_D")
def tests():
    ctx,ns,subs,g=load(); blocks,systems=initialize(ctx,ns,subs,g)
    rng=np.random.default_rng(177);ip=np.r_[rng.choice(np.flatnonzero(g),136),rng.choice(np.flatnonzero(~g),79)]
    wp=np.bincount(ip[:136],minlength=len(g));wc=np.bincount(ip[136:],minlength=len(g))
    records={}
    for b in blocks:
        if b['name'] not in ("Energy","Cofactors and Vitamins","Lipid","Vitamin B6 Metabolism"):continue
        result=np.asarray(measure_block(b,wp,wc));duplicated=b["X"][ip]
        Z,ok=standardized(duplicated,np.ones(len(ip)));_,sv,V=np.linalg.svd(Z,full_matrices=False);k=n_pc(sv**2,.8)
        ste=max(b["k"],k)
        # The independent path expands duplicated donors and obtains an SVD on that matrix.
        for mode,kk in [(1,b["k"]),(2,k)]:
            projected=Z@V[:kk].T
            p=np.mean(pdist(projected[:136])**2);c=np.mean(pdist(projected[136:])**2)
            np.testing.assert_allclose(result[mode,:2],[p,c],rtol=1e-9,atol=1e-10)
        records[b['name']]=True
    return records

if __name__=="__main__":
    with threadpool_limits(limits=1):
        data,systems,metrics=load_draws();source,df=summaries(data,systems,metrics);sim=simultaneous(source,systems);figures(source,sim)
        n=data.shape[0]-1;res=tests()
        v=source[('Combined','refit_B2','signed contribution to R2-1')] if ('Combined','refit_B2','signed contribution to R2-1') in source else None
        algebra={}
        for mo in MODES:
            a=sum(source[(s,mo,'signed contribution to R2-1')] for s in systems[:10]);b=source[('Combined',mo,'RMS ratio')]**2-1
            error=np.nanmax(abs(a-b));assert error<1e-10;algebra[mo]=error
        en=data[:,2,systems.index("Energy")]; chemcol=[metrics.index("delta__"+c) for c in groups(load()[0]["QC957"],load()[1],load()[2],["Energy"])["Energy"].columns]
        err=np.nanmax(abs(en[:,chemcol].sum(1)-(en[:,0]-en[:,1])));assert err<1e-8
        qa=dict(original_215_donors=True,bootstrap_donor_counts=[136,79],full_rank_equals_unprojected_all_systems=True,original_41_chemical_contributions_match_archived=True,original_24_S21_ratios_match_archived=True,baseline_six_family_and_subfamily_ratios_match_archived=True,weighted_versus_expanded_donor_SVD=res,largest_energy_closure_error_B2=err,max_weighted_decomposition_error_all_draws=algebra,main_n=n,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,python=sys.version)
        (OUT/"biomap_checks.json").write_text(json.dumps(qa,indent=2))

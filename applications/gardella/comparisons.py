"""Common-donor, temporal and original-source comparisons."""
import json,zipfile,re,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist,squareform
from sklearn.model_selection import KFold
from geometry import cor,rank5,fit,decompose,count

def crossmodal(res,groups):
    modalities=['QC957','Immune','Quest','Species','KEGG']
    saved={k:res.cross[k] for k in modalities}
    common=set.intersection(*(set(z[0].index) for z in saved.values()))
    for a,b in itertools.combinations(modalities,2):
        ra,da,ia=saved[a];rb,db,ib=saved[b]
        for scope,ii in [('five_common',sorted(common)),('pairwise',sorted(set(ia)&set(ib)))]:
            for lab in [False,True]:
                ids=[i for i in ii if groups[i]==lab];u,v=ia.get_indexer(ids),ib.get_indexer(ids)
                x,y=da[np.ix_(u,u)],db[np.ix_(v,v)];tri=np.triu_indices(len(u),1)
                ar,br=ra.loc[ids],rb.loc[ids];hi,bi=ar>=ar.quantile(.9),br>=br.quantile(.9)
                res.add('cross_modal',scope=scope,a=a,b=b,group='P' if lab else 'C',n=len(ids),radius_rho=cor(ar.values,br.values),distance_rho=cor(x[tri],y[tri]),top5=np.minimum(rank5(x),rank5(y)).sum(1).mean()/5,upper_decile_shared=(hi&bi).sum(),upper_decile_union=(hi|bi).sum())
    pairs=pd.DataFrame(res.tables['paired_profiles']);pairs=pairs[(pairs.context.isin(modalities)) & pairs.representation.str.startswith('system/')]
    for group,p in pairs.groupby('group'):
        for visit in ['baseline_radius','followup_radius']:
            wide=p.pivot(index='donor',columns=['context','representation'],values=visit)
            for a,b in itertools.combinations(modalities,2):
                w=wide[[a,b]].dropna();corr=w.corr(method='spearman').loc[a,b]
                for k,row in corr.iterrows():
                    for l,v in row.items():res.add('cross_systems',group=group,visit=visit,a=a,system_a=k,b=b,system_b=l,n=len(w),rho=v)

def clinical_analysis(res,ctx,group,cs,base):
    pairs=pd.DataFrame(res.tables['paired_profiles'])
    for (name,key),tab in pairs[(pairs.group=='P')&pairs.context.isin(ctx)&(~pairs.context.str.contains(r'RAND|DANA|NLT|PSQI|GSRS'))].groupby(['context','representation']):
        tab=tab.set_index('donor')
        for v,r in [('tp1','baseline_radius'),('tp2','followup_radius')]:
            for c in cs[v]:
                z=pd.concat([tab[r],cs[v][c]],axis=1,join='inner').dropna()
                res.add('clinical_radius',context=name,representation=key,visit=v,scale=c,n=len(z),rho=cor(z.iloc[:,0].values,z.iloc[:,1].values))
    pf=next(c for c in cs['tp1'] if 'Physical Functioning' in c)
    for name in ['QC957','QC730','ZIP730','QC957sub','Quest','Immune','Species','KEGG']:
        x,y,lab=ctx[name]
        ids=x.index.intersection(y.index).intersection(group[group].index)
        design=base.loc[ids,['age','gender','illness_duration']].copy()
        design['pf']=cs['tp1'][pf].reindex(ids);design=design.dropna();ids=design.index
        cov=pd.get_dummies(design.drop(columns='pf'),columns=['gender','illness_duration'],drop_first=True,dtype=float)
        M=np.column_stack([np.ones(len(ids)),cov,design.pf])
        for fold,(tr,te) in enumerate(KFold(5,shuffle=True,random_state=291126).split(ids)):
            res.add('folds',context=name,fold=fold,test_ids='|'.join(ids[te]))
            a=x.loc[ids].values;b=y.loc[ids].values
            m,s,ok=fit(a,tr,'native' if name in ['Species','KEGG'] else 'SD')
            a=(a[:,ok]-m[ok])/s[ok];b=(b[:,ok]-m[ok])/s[ok]
            keys=lab.loc[x.columns[ok]].values;zs=[];ys=[]
            for k in np.unique(keys):
                sel=keys==k;e,w=decompose(a[tr][:,sel]);w=w[:count(e,.80)]
                aa=a[:,sel]@w.T;bb=b[:,sel]@w.T;zs.append(aa);ys.append(bb)
                loss(res,name,k,fold,M,tr,te,aa,bb,ids)
            loss(res,name,'ALL',fold,M,tr,te,np.column_stack(zs),np.column_stack(ys),ids)

def loss(res,name,k,fold,M,tr,te,aa,bb,ids):
    if np.linalg.matrix_rank(M[tr])<M.shape[1]:raise ValueError('singular training design')
    pred=[m[te]@np.linalg.lstsq(m[tr],aa[tr],rcond=None)[0] for m in (M[:,:-1],M)]
    for label,target in [('tp1',aa),('tp2',bb)]:
        l0,l1=[np.mean((target[te]-pr)**2,axis=1) for pr in pred]
        for i,v,j in zip(ids[te],l0,l1):res.add('heldout_losses',context=name,system=k,donor=i,fold=fold,visit=label,base=v,with_pf=j)

def reproduction(scratch,res,out):
    raw=scratch/'biomap_geometry_phase1_20261128'
    z=zipfile.ZipFile(raw/'BioMapAI_commit.zip')
    def read(s):return pd.read_csv(z.open(next(i for i in z.namelist() if i.endswith('/'+s))),index_col=0)
    meta=read('Metadata_061523.csv')
    files={'Immune':'Immune_residue.csv','Quest':'Quest_lab_maaslined.csv','Metabolome':'Metabolomics_masslined.csv','Species':'Specie_abundance_maaslined.csv','KEGG':'KEGG_maaslined.csv','Clinical':'codes/AI/input/score.csv'}
    outdir=out/'PCoA';outdir.mkdir(exist_ok=True)
    inv=[i for i in z.namelist() if i.endswith(('saved_model.pb','.ipynb','.py','.R','.h5','requirements.txt'))]
    (outdir/'repository_inventory.txt').write_text('\n'.join(inv))
    for name,src in files.items():
        table=read(src);table=table if name=='Clinical' else table.T
        v=table.to_numpy(float);m=meta.loc[table.index];assert np.isfinite(v).all()
        # vegan Bray sums signed input totals in the denominator. scipy Bray differs for signed values.
        num=squareform(pdist(v,'cityblock'));tot=v.sum(1);den=tot[:,None]+tot[None,:]
        d=np.divide(num,den,out=np.full_like(num,np.nan),where=den!=0);np.fill_diagonal(d,0)
        invalid=(~np.isfinite(d)|(d<0))[np.triu_indices(len(d),1)].sum()
        if not invalid:
            dd=d*d;B=-.5*(dd-dd.mean(0)-dd.mean(1)[:,None]+dd.mean())
            e,w=np.linalg.eigh(B);e=e[::-1];w=w[:,::-1];coord=w[:,:2]*np.sqrt(np.maximum(e[:2],0))
            pd.DataFrame({'visit':table.index,'group':m.study_ptorhc.to_numpy(),'axis1':coord[:,0],'axis2':coord[:,1]}).to_csv(outdir/(name+'.csv'),index=False)
            inertia=e[:2].sum()/e[e>0].sum()
        else:inertia=np.nan
        np.savez_compressed(outdir/(name+'_dist.npz'),ids=np.array(table.index,dtype=str),distances=d)
        res.add('PCoA_reproduction',modality=name,source=src,visits=len(d),axes=v.shape[1],negative_entries=(v<0).sum(),invalid_pairs=invalid,positive_inertia_2d=inertia,status='method reconstruction' if not invalid else 'partial: signed residuals, invalid Bray pairs')
        for gr,sub in m.groupby('study_ptorhc'):
            for t,mt in sub.groupby('timepoints'):
                vals=table.loc[mt.index];res.add('IQR_visits',modality=name,group=gr,visit=t,n=len(vals),median_feature_IQR=(vals.quantile(.75)-vals.quantile(.25)).median())
            by=[table.loc[sub[sub.timepoints==t].index].set_axis(sub.loc[sub.timepoints==t,'sample_id_tp1']) for t in ['tp1','tp2']]
            ids=by[0].index.intersection(by[1].index)
            a,b=[v.loc[ids].values for v in by]
            msb=2*np.var((a+b)/2,axis=0,ddof=1);msw=np.mean((a-b)**2,axis=0)/2
            icc=np.divide(msb-msw,msb+msw,out=np.full_like(msb,np.nan),where=msb+msw>0)
            for axis,value in zip(table.columns,icc):res.add('ICC_paired',modality=name,group=gr,n=len(ids),feature=axis,icc1=value)
    # Follow-up compositional sensitivity on the same donors as the Hellinger profiles.
    z2=zipfile.ZipFile(raw/'omics.zip')
    for name,fn in [('KEGG','KEGG'),('Species','Specie Abundance')]:
        frame=pd.read_csv(z2.open('Omics_Dataset/'+fn+'.csv'),index_col=0).T
        m=meta.loc[frame.index];frame=frame[m.timepoints.eq('tp1')];m=m.loc[frame.index];g=m.study_ptorhc.eq('MECFS').values
        a=frame.to_numpy();a=a/a.sum(1,keepdims=True);pc=a[a>0].min()/2
        log=np.log(a+pc);clr=log-log.mean(1,keepdims=True)
        for k,d in [('Hellinger',pdist(np.sqrt(a))),('Bray',pdist(a,'braycurtis')),('CLR',pdist(clr))]:
            dd=squareform(d);u=dd[np.ix_(g,g)][np.triu_indices(g.sum(),1)];v=dd[np.ix_(~g,~g)][np.triu_indices((~g).sum(),1)]
            res.add('compositional_sensitivity',modality=name,metric=k,pseudocount=pc if k=='CLR' else np.nan,ratio=np.sqrt((u*u).mean()/(v*v).mean()),rho_Hellinger=cor(d,pdist(np.sqrt(a))))

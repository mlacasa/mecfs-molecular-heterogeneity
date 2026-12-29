"""Scoped cfRNA preparation, diagnostics and guarded mean application."""
import json,hashlib,shutil,sys
from pathlib import Path
import numpy as np
import pandas as pd

H4='20261110T081628703998Z_GSE293840_normalization_v001'
OLD='20261110T082226348539Z_GSE293840_pathways_v002'
META='20261113T190018245730Z_GSE293840_minimal_metadata_v001'
BRANCHES=['primary_TMM','strict10_TMM','edgeR_default_TMM','primary_RLE','no_MT_rRNA_TMM']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,obj):p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8')
def stage(w,root):
 import psutil
 assert shutil.disk_usage(w).free>3*1024**3 and psutil.virtual_memory().available>2*1024**3
 paths={};deps=[]
 for rid,names in [(H4,['normalization_bundle.rds']),(META,['minimal_metadata.csv']),
                   (OLD,[b+s for b in BRANCHES for s in ['_coverage.csv','_scores.csv']])]:
  canonical=root/'06_results/runs'/rid
  expected={x['path']:x['sha256'] for x in json.loads((canonical/'publication_manifest.json').read_text())['files']}
  for name in names:
   source=w.parent/rid/'results'/name
   if not source.exists():source=canonical/'results'/name
   assert sha(source)==expected['results/'+name]
   target=w/'inputs'/name;assert not target.exists();shutil.copyfile(source,target)
   paths[name]=str(target);deps.append({'path':f'06_results/runs/{rid}/results/{name}','sha256':sha(target)})
 gmt=root/'02_metadata/raw/pathways/Hallmark_2026.1_Hs_20261110/h.all.v2026.1.Hs.symbols.gmt'
 target=w/'inputs'/gmt.name;shutil.copyfile(gmt,target);paths['gmt']=str(target)
 deps.append({'path':gmt.relative_to(root).as_posix(),'sha256':sha(target)})
 write(w/'inputs/paths.json',paths);write(w/'results/DEPENDENCIES.json',deps)
 write(w/'results/RESOURCE_BUDGET.json',{'incremental_GiB':3,'free_bytes':shutil.disk_usage(w).free,'available_RAM_bytes':psutil.virtual_memory().available,'maximum_child_RSS_GiB':8,'maximum_seconds':900})
 sys.path.insert(0,str(root/'04_scripts/00_setup'));from provenance import environment_evidence
 for profile in ['bulk_r','bulk_python']:
  e=environment_evidence(root,profile);write(w/'results'/(profile+'_evidence.json'),e)
  shutil.copyfile(root/e['validation_file'],w/'results'/(profile+'_validation.json'))
 params=json.loads((w/'parameters.yaml').read_text());params['protocol']='05_analysis/cfrna/GSE293840_MEAN_REVIEW_V2.md';write(w/'parameters.yaml',params)

def design(meta,mode='main'):
 if len(meta)!=168 or not meta.sample_id.is_unique or not meta.matrix_column.is_unique:raise ValueError('Bad participant axes')
 if set(meta.phenotype)!={'HC','MECFS'} or set(meta.sex)!={'F','M'} or set(meta.test_site)!={'ITH','LA','NYC'}:raise ValueError('Bad covariates')
 d=meta.copy()
 if mode=='women':d=d[d.sex=='F']
 if mode=='Ithaca':d=d[d.test_site=='ITH']
 if mode=='no_LA':d=d[d.test_site!='LA']
 x={'intercept':np.ones(len(d)),'case':(d.phenotype=='MECFS').astype(float).to_numpy()}
 if d.sex.nunique()>1:x['male']=(d.sex=='M').astype(float).to_numpy()
 for site in sorted(d.test_site.unique())[1:]:
  x['site_'+site]=(d.test_site==site).astype(float).to_numpy()
 if mode=='sex_site':
  for site in ['LA','NYC']:x['male_site_'+site]=x['male']*x['site_'+site]
 X=pd.DataFrame(x,index=d.index)
 if np.linalg.matrix_rank(X)!=X.shape[1]:raise ValueError('Rank deficient design')
 return d,X

def diagnostics(w,root):
 o=w/'results';meta=pd.read_csv(o/'analysis_metadata.csv');d,X=design(meta);x=X.to_numpy()
 q,r=np.linalg.qr(x,mode='reduced');pinv=np.linalg.solve(r,q.T);h=(q*q).sum(1)
 pd.concat([d[['sample_id']],X],axis=1).to_csv(o/'design_matrix.csv',index=False)
 d.groupby(['test_site','sex','phenotype']).size().unstack(fill_value=0).to_csv(o/'design_cells.csv')
 pd.DataFrame({'sample_id':d.sample_id,'leverage':h}).to_csv(o/'leverage.csv',index=False)
 fits=[];loo=[];resid=[]
 for b in BRANCHES:
  ys=pd.read_csv(o/'scores'/f'{b}.csv',index_col=0);assert ys.columns.tolist()==meta.sample_id.tolist()
  for path,row in ys.iterrows():
   y=row.to_numpy();beta=pinv@y;e=y-x@beta
   leave=beta[1]-pinv[1]*e/(1-h)
   fits.append({'branch':b,'pathway':path,'beta_diagnostic':beta[1],'residual_sd':np.sqrt(e@e/(len(y)-x.shape[1])),
    'loo_min':min(leave),'loo_max':max(leave),'loo_sign_flips':int(np.sum(np.sign(leave)!=np.sign(beta[1]))),
    'residual_max_abs':max(abs(e))})
   if b=='primary_TMM':
    for i,id in enumerate(d.sample_id):
     loo.append({'pathway':path,'omitted':id,'beta':leave[i]});resid.append({'pathway':path,'sample_id':id,'fitted':(x@beta)[i],'residual':e[i]})
 for name,rows in [('fit_diagnostics',fits),('leave_one_out',loo),('residuals',resid)]:pd.DataFrame(rows).to_csv(o/(name+'.csv'),index=False)
 modes={}
 for mode in ['main','women','Ithaca','no_LA','sex_site']:
  dd,xx=design(meta,mode);modes[mode]={'n':len(dd),'cases':int((dd.phenotype=='MECFS').sum()),'rank':xx.shape[1],'df':len(dd)-xx.shape[1]}
 write(o/'DESIGN_AUDIT.json',{'n':168,'rank':x.shape[1],'df':168-x.shape[1],'condition':float(np.linalg.cond(x)),
  'max_leverage':float(max(h)),'h_gt_half':int(np.sum(h>.5)),'modes':modes,
  'inference_computed':False,'no_person_exclusions':True})

def compute(w,root):
 sys.path.insert(0,str(root/'04_scripts/00_setup'));from analysis_branch_gate import check
 run=json.loads((w/'run.json').read_text());assert check(root,'GSE293840_MEAN_SCORES','GSE293840','H8','mean_models_python',True)==run['analysis_branch']
 from mean_models import fit_hc3,adjust_nominal_family
 from scipy.stats import t
 o=w/'results';prep=Path(json.loads((w/'inputs/preparation.json').read_text())['workspace'])
 meta=pd.read_csv(prep/'results/analysis_metadata.csv');cov=pd.read_csv(prep/'results/primary_TMM_coverage.csv');keys=cov.pathway.tolist()
 old=pd.read_csv(prep/'results/fit_diagnostics.csv').set_index(['branch','pathway'])
 rows=[];audit=[];betaerr=[]
 for mode in ['main','women','Ithaca','no_LA','sex_site']:
  d,X=design(meta,mode);x=X.to_numpy();q,r=np.linalg.qr(x,mode='reduced');pi=np.linalg.solve(r,q.T);h=(q*q).sum(1)
  for branch in (BRANCHES if mode=='main' else ['primary_TMM']):
   ys=pd.read_csv(prep/'results/scores'/f'{branch}.csv',index_col=0)
   assert ys.columns.tolist()==meta.sample_id.tolist()
   for key in keys:
    info={'key':key,'pathway':key,'branch':branch,'population':mode}
    if key not in ys.index:fit={'estimate':None,'se':None,'ci_low':None,'ci_high':None,'p_value':None,'reason':'INSUFFICIENT_COVERAGE','n':len(d),'n_case':int((d.phenotype=='MECFS').sum()),'n_control':int((d.phenotype=='HC').sum()),'df':len(d)-x.shape[1]}
    else:
     y=ys.loc[key,d.sample_id].to_numpy();fit=fit_hc3(y,x,d.sample_id.tolist(),X.columns.tolist())
     if mode=='main':betaerr.append(abs(fit['estimate']-old.loc[(branch,key),'beta_diagnostic']))
     if mode=='main' and branch=='primary_TMM':
      b=pi@y;e=y-x@b;v=(pi*(e/(1-h))**2)@pi.T;se=np.sqrt(v[1,1]);df=len(d)-x.shape[1];crit=t.ppf(.975,df)
      vals=[b[1],se,b[1]-crit*se,b[1]+crit*se,2*t.sf(abs(b[1]/se),df)]
      err=max(abs(np.asarray(vals)-[fit[k] for k in ['estimate','se','ci_low','ci_high','p_value']]))
      assert err<1e-8;audit.append(float(err))
    rows.append(info|fit)
 main=adjust_nominal_family([r for r in rows if r['population']=='main' and r['branch']=='primary_TMM'],keys)
 # Independent BY implementation, including all nominal positions.
 ps=np.array([r['p_value'] if r['p_value'] is not None else 1 for r in main]);ix=np.argsort(ps);raw=ps[ix]*50*sum(1/np.arange(1,51))/np.arange(1,51);adj=np.minimum(1,np.minimum.accumulate(raw[::-1])[::-1]);qq=np.empty(50);qq[ix]=adj
 assert all(r['q_value'] is None or abs(r['q_value']-qq[i])<1e-12 for i,r in enumerate(main))
 pd.DataFrame(main).to_csv(o/'primary_effects.csv',index=False)
 pd.DataFrame([r for r in rows if r['population']!='main' or r['branch']!='primary_TMM']).to_csv(o/'sensitivity_effects.csv',index=False)
 meta.to_csv(o/'target_population.csv',index=False)
 assert max(betaerr)<1e-8
 write(o/'INFERENCE_AUDIT.json',{'main_nominal':50,'estimated':len(audit),'QR_HC3_max_error':max(audit),'diagnostic_beta_max_error':max(betaerr),'BY_verified':True,
  'n_people':168,'exclusions':0,'nominal_p_lt_05':sum(r['p_value'] is not None and r['p_value']<.05 for r in main),
  'BY_discoveries':sum(r['reject_by_05'] is True for r in main),'coverage_calibrated':False})

if __name__=='__main__':
 mode=sys.argv[1];w=Path(sys.argv[2]);root=Path(sys.argv[3]);{'stage':stage,'diagnostics':diagnostics,'compute':compute}[mode](w,root)

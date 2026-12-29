# D070 descriptive scores, fixed representation; no disease effects/tests.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)%in%c(2L,3L))
mode<-if(length(args)==3L)args[3] else 'GSVA_standard'
stopifnot(mode%in%c('GSVA_standard','tie_average'))
.libPaths(c(normalizePath(args[2],winslash="/"),.Library));options(warn=1)
suppressPackageStartupMessages({library(GSVA);library(BiocParallel);library(jsonlite)})
stopifnot(as.character(packageVersion('GSVA'))=='2.4.9')
for(p in c('GSVA','BiocParallel','jsonlite'))stopifnot(startsWith(normalizePath(find.package(p),winslash='/'),normalizePath(args[2],winslash='/')))
if(mode=='tie_average') {
  script_path<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
  source(file.path(dirname(script_path),'ssgsea_tie_average.R'))
}
ss<-function(x,sets,audit=FALSE) {
  stopifnot(!anyDuplicated(rownames(x)),all(is.finite(x)),all(lengths(sets)>=10),all(lengths(sets)<nrow(x)))
  param<-ssgseaParam(x,sets,minSize=10,alpha=.25,normalize=FALSE,checkNA='yes',use='all.obs',verbose=FALSE)
  if(audit) {
    z<-GSVA:::.filterAndMapGenesAndGeneSets(param,removeConstant=FALSE,removeNzConstant=FALSE,verbose=FALSE,BPPARAM=SerialParam())
    stopifnot(identical(dimnames(z$filteredDataMatrix),dimnames(x)),identical(z$filteredDataMatrix,x),setequal(names(z$filteredMappedGeneSets),names(sets)))
    for(n in names(sets))stopifnot(setequal(rownames(x)[z$filteredMappedGeneSets[[n]]],sets[[n]]))
  }
  z<-if(mode=='tie_average')ssgsea_tie_average(x,sets) else gsva(param,verbose=FALSE,BPPARAM=SerialParam(progressbar=FALSE))
  stopifnot(setequal(rownames(z),names(sets)),identical(colnames(z),colnames(x)),all(is.finite(z)))
  z[names(sets),,drop=FALSE]
}
walk<-function(x,genes) {
  r<-as.integer(rank(x,ties.method='average'));ord<-order(r,decreasing=TRUE);hit<-names(x)[ord]%in%genes
  weights<-abs(r[ord])^.25
  sum(cumsum(ifelse(hit,weights/sum(weights[hit]),-1/sum(!hit))))
}
boolean<-function(x) {
  z<-tolower(as.character(x));stopifnot(!anyNA(z),all(z%in%c('true','false')))
  z=='true'
}
checks<-function() {
  stopifnot(identical(boolean(c('True','False','TRUE','FALSE')),c(TRUE,FALSE,TRUE,FALSE)))
  x<-cbind(1:40,40:1,c(21:40,1:20),c(11:40,1:10));x<-rbind(x,rep(5,4))
  dimnames(x)<-list(paste0('g',1:41),paste0('s',1:4));gs<-list(A=paste0('g',1:10),B=paste0('g',20:30))
  z<-ss(x,gs,TRUE);expected<-sapply(seq_len(ncol(x)),function(j)vapply(gs,function(g)walk(x[,j],g),0.0))
  stopifnot(max(abs(z-expected))<1e-10,z['A',1]<z['A',2])
  stopifnot(max(abs(ss(log2(x+1),gs)-z))<1e-10,max(abs(ss(x[,4:1],gs)-z[,4:1]))<1e-10)
  tied<-x;tied[1:20,]<-0
  t1<-ss(tied,gs,TRUE);t2<-ss(tied[41:1,],gs,TRUE)
  stopifnot(max(abs(t1-t2))>0)
  list(walk_max_error=max(abs(z-expected)),direction=TRUE,monotone_invariance=TRUE,column_equivariance=TRUE,constant_row_retained=TRUE,tie_order_difference=max(abs(t1-t2)))
}
synthetic<-if(mode=='tie_average')tie_average_checks() else checks()
if(args[1]=='--self-check'){print(synthetic);quit(status=0)}
w<-normalizePath(args[1],winslash='/');o<-file.path(w,'results')
stopifnot(!file.exists(file.path(o,'COMPUTE_REVIEW.json')))
wj<-function(x,n)write_json(x,file.path(o,n),auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
wc<-function(x,n)write.csv(x,file.path(o,n),row.names=FALSE,na='NA')
wj(synthetic,'SYNTHETIC_CHECKS.json')
paths<-fromJSON(file.path(w,'inputs/paths.json'));meta<-read.csv(paths[['analysis_metadata.csv']],stringsAsFactors=FALSE)
members<-read.csv(paths[['hallmark_member_audit.csv']],stringsAsFactors=FALSE,na.strings='',check.names=FALSE)
mapping<-read.csv(paths[['gene_mapping_audit.csv']],stringsAsFactors=FALSE,na.strings='',check.names=FALSE)
qc<-read.csv(paths[['pseudobulk_QC.csv']],stringsAsFactors=FALSE)
background<-fromJSON(paths[['fixed_background_ensembl.json']]);mt<-fromJSON(paths[['MT_symbol_ids_by_population.json']])
popnames<-c(B='B cells',CD4T='CD4+ T cells',CD8T='CD8+ T cells',NK='NK cells',Monocytes='Monocytes')
masks<-c('main','without_intersection','without_union','without_platelet_signal','without_MT','without_union_platelet_MT')
nominal<-unique(members$pathway);stopifnot(length(nominal)==50,nrow(meta)==116,length(unique(meta$donor))==58)
base<-which(meta$visit=='D1');post<-which(meta$visit=='D2');post<-post[match(meta$donor[base],meta$donor[post])];stopifnot(all(meta$donor[base]==meta$donor[post]))
catalog<-setNames(vapply(nominal,function(n)unique(members$catalog_size[members$pathway==n]),1L),nominal)
allsets<-list(CHIP=setNames(lapply(nominal,function(n)members$ensembl_id[members$pathway==n & !is.na(members$ensembl_id)]),nominal))
native<-mapping[boolean(mapping$original_symbol_unique),];stopifnot(!anyDuplicated(native$original_symbol),!anyNA(native$ensembl_id))
allsets$original_symbol<-setNames(lapply(nominal,function(n){ix<-match(members$symbol[members$pathway==n],native$original_symbol);native$ensembl_id[ix[!is.na(ix)]]}),nominal)
common<-Reduce(intersect,background)
scores_long<-list();delta_long<-list();disposition<-list();universe_records<-list();diagnostics<-list();sensitivity<-list();technical<-list();influence<-list();all_bundles<-list()
random_order_audit<-list()
for(slug in names(popnames)) {
  flags<-read.csv(paths[[paste0(slug,'_gene_flags.csv')]],stringsAsFactors=FALSE)
  bundles<-list();main<-readRDS(paths[[paste0(slug,'_main_normalized.rds')]])
  stopifnot(identical(colnames(main$logCPM),meta$accession),identical(rownames(main$logCPM),flags$ensembl_id),identical(main$metadata,meta))
  run_branch<-function(x,branch,bg,map='CHIP',mask='main',reverse=FALSE) {
    bg<-sort(bg,method='radix',decreasing=reverse);stopifnot(!anyDuplicated(bg),all(bg%in%rownames(x)))
    y<-x[bg,,drop=FALSE];gs<-lapply(allsets[[map]],intersect,y=bg);count<-lengths(gs)
    use<-count>=10 & count/catalog>=.5
    if(grepl('^mask_',branch)) {
      expected<-c(B=45L,CD4T=43L,CD8T=44L,NK=47L,Monocytes=45L)[slug]
      stopifnot(sum(use)==expected)
    }
    z<-matrix(NA_real_,50,116,dimnames=list(nominal,meta$accession))
    z[use,]<-ss(y,gs[use],TRUE)
    if(mode=='tie_average' && branch=='mask_main__CHIP') {
      set.seed(2026111471+match(slug,names(popnames)))
      for(rep in 1:2)for(j in seq_len(ncol(y))) {
        changed<-ssgsea_tie_average(y[sample(nrow(y)),j,drop=FALSE],gs[use])
        err<-max(abs(changed[,1]-z[use,j]));stopifnot(err<=1e-8)
        random_order_audit[[length(random_order_audit)+1L]]<<-data.frame(population=slug,permutation=rep,library=meta$accession[j],max_abs_error=err)
      }
    }
    delta<-z[,post,drop=FALSE]-z[,base,drop=FALSE];colnames(delta)<-meta$donor[base]
    bundles[[branch]]<<-list(scores=z,delta=delta,background=bg,sets=gs,candidate=use,mapping=map,mask=mask)
    disposition[[length(disposition)+1L]]<<-data.frame(population=slug,branch=branch,mapping=map,pathway=nominal,catalog_size=as.integer(catalog),members=count,evaluable=use,reason=ifelse(use,'SCORED','INSUFFICIENT_COVERAGE'))
    universe_records[[length(universe_records)+1L]]<<-data.frame(population=slug,branch=branch,ensembl_id=bg)
    rr<-matrixStats::rowRanges(y);constant<-rr[,1]==rr[,2]
    diagnostics[[length(diagnostics)+1L]]<<-data.frame(population=slug,branch=branch,library=meta$accession,background_genes=nrow(y),constant_rows=sum(constant),tied_gene_fraction=apply(y,2,function(v)mean(duplicated(v)|duplicated(v,fromLast=TRUE))),evaluable_paths=sum(use))
    scores_long[[length(scores_long)+1L]]<<-data.frame(population=slug,branch=branch,pathway=rep(nominal,116),library=rep(meta$accession,each=50),donor=rep(meta$donor,each=50),visit=rep(meta$visit,each=50),score=as.vector(z))
    delta_long[[length(delta_long)+1L]]<<-data.frame(population=slug,branch=branch,pathway=rep(nominal,58),donor=rep(meta$donor[base],each=50),delta=as.vector(delta))
    cat(slug,branch,sum(use),'sets\n');flush.console()
  }
  for(mask in masks) {
    b<-if(mask=='main')main else readRDS(paths[[paste0(slug,'_',mask,'_normalized.rds')]])
    stopifnot(identical(b$metadata,meta),identical(dimnames(b$logCPM),dimnames(main$logCPM)))
    for(map in names(allsets))run_branch(b$logCPM,paste0('mask_',mask,'__',map),background[[slug]],map,mask)
  }
  methods<-readRDS(paths[[paste0(slug,'_method_sensitivities.rds')]])
  for(n in c('TMM_prior0p5','ratio_prior2'))run_branch(methods[[n]],n,background[[slug]])
  for(map in names(allsets)) {
    for(k in c(6,29))run_branch(main$logCPM,paste0('filter_',k,'__',map),flags$ensembl_id[flags$donors_raw_CPM_ge1>=k],map)
    run_branch(main$logCPM,paste0('common__',map),common,map)
    run_branch(main$logCPM,paste0('without_MT_genes__',map),setdiff(background[[slug]],mt[[slug]]),map)
  }
  run_branch(main$logCPM,'reverse_order__CHIP',background[[slug]],reverse=TRUE)
  primary<-bundles[['mask_main__CHIP']]
  for(branch in setdiff(names(bundles),'mask_main__CHIP')) for(contrast in c('baseline','delta')) {
    a<-if(contrast=='baseline')primary$scores[,base,drop=FALSE] else primary$delta
    b<-if(contrast=='baseline')bundles[[branch]]$scores[,base,drop=FALSE] else bundles[[branch]]$delta
    for(n in nominal) {
      ok<-all(is.finite(a[n,]))&&all(is.finite(b[n,]))&&sd(a[n,])>0&&sd(b[n,])>0
      rho<-if(ok)cor(a[n,],b[n,],method='spearman') else NA_real_
      rms<-if(ok)sqrt(mean(((b[n,]-mean(b[n,]))-(a[n,]-mean(a[n,])))^2))/sd(a[n,]) else NA_real_
      sensitivity[[length(sensitivity)+1L]]<-data.frame(population=slug,branch=branch,contrast=contrast,pathway=n,evaluable=ok,spearman=rho,centered_RMS_over_primary_SD=rms,max_abs_score_difference=if(ok)max(abs(b[n,]-a[n,])) else NA_real_,alert=if(ok)rho<.9 else NA)
    }
  }
  q<-qc[qc$population==popnames[slug]&qc$mask=='main',];q<-q[match(meta$accession,q$library),]
  tech<-data.frame(log10_UMI=log10(q$UMI),MT=q$MT_UMI_fraction,platelet=q$platelet_UMI_fraction,globin=q$globin_UMI_fraction)
  for(contrast in c('baseline','delta')) {
    a<-if(contrast=='baseline')primary$scores[,base,drop=FALSE] else primary$delta
    t<-if(contrast=='baseline')tech[base,] else tech[post,]-tech[base,]
    for(group in c('case','control')) {
      idx<-which(meta$group[base]==group)
      for(n in nominal[primary$candidate]) {
        v<-a[n,idx];ssq<-(v-mean(v))^2;frac<-if(sum(ssq)>0)ssq/sum(ssq) else rep(NA_real_,length(v))
        influence[[length(influence)+1L]]<-data.frame(population=slug,contrast=contrast,group=group,pathway=n,donor=meta$donor[base][idx],SS_fraction=frac,alert=frac>.4)
        for(metric in names(t)) {
          ok<-sd(v)>0&&sd(t[idx,metric])>0;rho<-if(ok)cor(v,t[idx,metric],method='spearman') else NA_real_
          technical[[length(technical)+1L]]<-data.frame(population=slug,contrast=contrast,group=group,pathway=n,metric=metric,n=length(idx),spearman=rho,alert=if(ok)abs(rho)>.7 else NA)
        }
      }
    }
  }
  saveRDS(bundles,file.path(o,paste0(slug,'_ssGSEA_bundle.rds')),compress='gzip')
  rm(b,main,methods,bundles);gc()
}
for(n in c('scores_long','delta_long','universe_records')) {
  con<-gzfile(file.path(o,paste0(n,'.csv.gz')),'wt');write.csv(do.call(rbind,get(n)),con,row.names=FALSE,na='NA');close(con)
}
for(n in c('disposition','diagnostics','sensitivity','technical','influence'))wc(do.call(rbind,get(n)),paste0(n,'.csv'))
if(mode=='tie_average')wc(do.call(rbind,random_order_audit),'random_order_audit.csv')
wc(meta,'analysis_metadata.csv')
capture.output(sessionInfo(),file=file.path(o,'R_sessionInfo.txt'))
for(n in c('ssgsea','.filterGenes','.filterAndMapGenesAndGeneSets','.fastRndWalk'))capture.output(get(n,asNamespace('GSVA')),file=file.path(o,paste0('installed_',n,'.txt')))
capture.output(showMethods('gsva',classes='ssgseaParam',includeDefs=TRUE),file=file.path(o,'installed_ssGSEA_method.txt'))
wj(list(compute_state='COMPLETE_PENDING_MANUAL_REVIEW',score_method=mode,GSVA_version=as.character(packageVersion('GSVA')),populations=5,branches_per_population=23,donors=58,libraries=116,primary_eligible=224,nominal_sets=50,alpha=.25,normalize=FALSE,constant_rows_removed=FALSE,canonical_order='radix Ensembl',rRNA_sensitivity='NOT_EVALUATED',disease_effects=FALSE,inferential_tests=FALSE,H8_automatically_approved=FALSE),'COMPUTE_REVIEW.json')
cat('Scores and technical diagnostics complete; manual review pending\n')

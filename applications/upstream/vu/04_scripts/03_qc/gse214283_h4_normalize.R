# D068 H4 only: normalization and descriptive diagnostics, no disease tests.
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
stopifnot(length(args)==2L)
w <- normalizePath(args[1],winslash="/",mustWork=TRUE)
lib <- normalizePath(args[2],winslash="/",mustWork=TRUE)
.libPaths(c(lib,.Library))
suppressPackageStartupMessages({library(edgeR);library(DESeq2);library(rhdf5);library(jsonlite)})
for(p in c("edgeR","DESeq2","rhdf5","jsonlite")) stopifnot(startsWith(normalizePath(find.package(p),winslash="/"),lib))
o <- file.path(w,"results");input <- file.path(w,"inputs")
stopifnot(!file.exists(file.path(o,"COMPUTE_REVIEW.json")))
wc <- function(x,n) write.csv(x,file.path(o,n),row.names=FALSE,na="")
wj <- function(x,n) write_json(x,file.path(o,n),auto_unbox=TRUE,pretty=TRUE,digits=16,na="null")
gm <- function(x) exp(mean(log(x)))
manual_log <- function(x,L,prior) {a<-prior*L/mean(L);log2(sweep(sweep(x,2,a,"+"),2,L+2*a,"/")*1e6)}
donor_detect <- function(cp,donor) rowSums(sapply(unique(donor),function(d)rowSums(cp[,donor==d,drop=FALSE]>=1)>0))
read_validity <- function(path) {
  raw<-h5read(path,"valid_masks");v<-as.character(raw)
  stopifnot(!anyNA(v),all(v %in% c("TRUE","FALSE")))
  matrix(v=="TRUE",nrow=nrow(raw),ncol=ncol(raw))
}
read_counts <- function(path,name,genes,libraries) {
  # rhdf5 reverses h5py C-order dimensions; fixture establishes this explicitly.
  x<-h5read(path,name)
  stopifnot(identical(dim(x),c(length(genes),length(libraries))),all(is.finite(x)),all(x>=0),all(x==floor(x)))
  stopifnot(identical(as.character(h5read(path,"ensembl_id")),genes),identical(as.character(h5read(path,"library")),libraries))
  dimnames(x)<-list(genes,libraries);storage.mode(x)<-"double";x
}
# Independent synthetic properties and cross-language axis fixture.
fixture<-h5read(file.path(input,"orientation_fixture.h5"),"counts")
stopifnot(identical(dim(fixture),c(3L,2L)),all(fixture[,1]==1:3),all(fixture[,2]==4:6))
valid_fixture<-read_validity(file.path(input,"orientation_fixture.h5"))
stopifnot(identical(valid_fixture,matrix(c(TRUE,FALSE,TRUE,TRUE),2)),!all(valid_fixture))
synthetic<-outer(1:1000,c(1,2,4,8));L<-colSums(synthetic)
nf<-calcNormFactors(synthetic,method="TMM",refColumn=2)
stopifnot(max(abs(nf-1))<1e-10,max(abs(sweep(cpm(synthetic),1,cpm(synthetic)[,1],"-")))<1e-9)
stopifnot(max(abs(cpm(synthetic,lib.size=L,log=TRUE,prior.count=2)-manual_log(synthetic,L,2)))<1e-10)
stopifnot(identical(as.numeric(donor_detect(matrix(c(1,0,1,0,0,1,0,1),2),c("a","a","b","b"))),c(1,1)))
sf<-estimateSizeFactorsForMatrix(synthetic,type="ratio");stopifnot(max(abs(sf/gm(sf)-c(1,2,4,8)/gm(c(1,2,4,8))))<1e-10)
wj(list(HDF5_orientation=TRUE,HDF5_boolean_enum=TRUE,depth_invariance=TRUE,logCPM_formula=TRUE,paired_donor_count=TRUE,ratio_depth_invariance=TRUE),"SYNTHETIC_CHECKS.json")
if(file.exists(file.path(input,"TEST_ONLY"))) {cat("Synthetic checks PASS\n");quit(status=0)}

meta<-read.csv(file.path(input,"analysis_metadata.csv"),stringsAsFactors=FALSE)
genes<-read.csv(file.path(input,"genes.csv"),stringsAsFactors=FALSE,check.names=FALSE)
qc<-read.csv(file.path(input,"pseudobulk_QC.csv"),stringsAsFactors=FALSE)
paths<-fromJSON(file.path(input,"hdf5_paths.json"))
stopifnot(nrow(meta)==116L,length(unique(meta$donor))==58L,!anyDuplicated(genes$ensembl_id),nrow(genes)==36601L,!anyNA(meta))
stopifnot(all(table(meta$donor)==2L),all(table(meta$visit)==58L))
wc(meta,"analysis_metadata.csv")
baseline<-which(meta$visit=="D1");follow<-match(meta$donor[baseline],meta$donor[meta$visit=="D2"]);follow<-which(meta$visit=="D2")[follow]
stopifnot(all(meta$donor[baseline]==meta$donor[follow]))
d<-meta[baseline,];d$group<-factor(d$group,levels=c("control","case"));d$sex<-factor(d$sex);d$age_bin<-factor(d$age_bin,levels=1:4);d$batch<-factor(d$batch)
X<-model.matrix(~group+sex+age_bin+batch,d);q<-qr(X);sv<-svd(X)$d
hat<-rowSums(qr.Q(q)[,seq_len(q$rank),drop=FALSE]^2)
wc(cbind(meta[baseline,],leverage=hat),"baseline_design_leverage.csv")
wc(data.frame(accession=meta$accession[baseline],X,check.names=FALSE),"candidate_baseline_design.csv")
cts<-lapply(c("sex","age_bin","batch"),function(v){tab<-as.data.frame(table(level=d[[v]],group=d$group));tab$covariate<-v;tab})
ct<-do.call(rbind,cts);wc(ct,"covariate_group_contingencies.csv")
design<-list(formula="~group+sex+age_bin+batch",n=58,columns=ncol(X),rank=q$rank,residual_df=58-q$rank,condition_unscaled=if(min(sv)>0)max(sv)/min(sv) else Inf,max_leverage=max(hat),leverage_gt_0p5=sum(hat>.5),contingency_cells_lt5=sum(ct$Freq<5),full_rank=q$rank==ncol(X),no_disease_fit=TRUE)
wj(design,"DESIGN_REVIEW.json")
masks<-c("main","without_intersection","without_union","without_platelet_signal","without_MT","without_union_platelet_MT")
pops<-c(B="B cells",CD4T="CD4+ T cells",CD8T="CD8+ T cells",NK="NK cells",Monocytes="Monocytes")
factor_tables<-list();distance_tables<-list();pc_tables<-list();corr_tables<-list();rms_tables<-list();summary_tables<-list();alerts<-list();metrics<-list()
alert<-function(pop,kind,key,value) {alerts[[length(alerts)+1L]]<<-data.frame(population=pop,kind=kind,key=key,value=value)}
for(slug in names(pops)) {
  cat("Starting",slug,"\n");flush.console()
  path<-paths[[slug]];pop<-pops[[slug]]
  validity<-read_validity(path)
  stopifnot(identical(dim(validity),c(6L,116L)),all(validity),identical(as.character(h5read(path,"mask_order")),masks))
  main<-read_counts(path,"main",genes$ensembl_id,meta$accession)
  Lmain<-colSums(main);cpraw<-sweep(main,2,Lmain,"/")*1e6
  n_detect<-donor_detect(cpraw,meta$donor);keep<-n_detect>=12L
  filter<-cbind(genes,donors_raw_CPM_ge1=n_detect,eligible_10pct=n_detect>=6,eligible_20pct=keep,eligible_50pct=n_detect>=29,all_zero=rowSums(main)==0)
  wc(filter,paste0(slug,"_gene_flags.csv"));stopifnot(sum(keep)>100L)
  ref<-which.min(abs(log(Lmain)-median(log(Lmain))))
  dists<-list();base_log<-NULL;all_errors<-numeric();range_nf<-numeric()
  branch_qc<-function(z,branch,do_pca=FALSE) {
    b<-t(z[keep,baseline,drop=FALSE]);delta<-t(z[keep,follow,drop=FALSE]-z[keep,baseline,drop=FALSE])
    dists[[branch]]<<-list(baseline=as.numeric(dist(b)),delta=as.numeric(dist(delta)))
    if(do_pca) {
      pc<-prcomp(b,center=TRUE,scale.=FALSE,rank.=2L);fr<-pc$sdev^2/sum(pc$sdev^2)
      pc_tables[[length(pc_tables)+1L]]<<-cbind(meta[baseline,],population=pop,branch=branch,PC1=pc$x[,1],PC2=pc$x[,2],PC1_fraction=fr[1],PC2_fraction=fr[2])
      qmain<-qc[qc$population==pop & qc$mask=="main",];qmain<-qmain[match(meta$accession[baseline],qmain$library),]
      tech<-data.frame(log10_UMI=log10(Lmain[baseline]),MT=qmain$MT_UMI_fraction,globin=qmain$globin_UMI_fraction,platelet=qmain$platelet_UMI_fraction)
      for(ax in 1:2) for(v in names(tech)) {
        rho<-cor(pc$x[,ax],tech[[v]],method="spearman")
        corr_tables[[length(corr_tables)+1L]]<<-data.frame(population=pop,branch=branch,axis=paste0("PC",ax),metric=v,spearman=rho)
        if(is.finite(rho)&&abs(rho)>.7)alert(pop,"PC_QC",paste(branch,ax,v,sep=":"),rho)
      }
    }
  }
  for(mask in masks) {
    x<-if(mask=="main")main else read_counts(path,mask,genes$ensembl_id,meta$accession)
    stopifnot(all(x<=main));L<-colSums(x)
    cq<-qc[qc$population==pop & qc$mask==mask,];cq<-cq[match(meta$accession,cq$library),]
    stopifnot(nrow(cq)==116L,all(L==cq$UMI),all(cq$cells>=50),all(L>=10000))
    nf<-calcNormFactors(x,lib.size=L,method="TMM",refColumn=ref,logratioTrim=.3,sumTrim=.05,doWeighting=TRUE,Acutoff=-1e10)
    effective<-L*nf;stopifnot(all(is.finite(nf)),all(nf>0),abs(gm(nf)-1)<1e-10)
    z<-cpm(x,lib.size=effective,log=TRUE,prior.count=2)
    er<-max(abs(z-manual_log(x,effective,2)));stopifnot(er<1e-10,all(is.finite(z)),identical(dim(z),dim(x)))
    # Preserve all genes; eligibility is a separate mask, never row deletion.
    saveRDS(list(logCPM=z,library_size=L,factor=nf,effective_library=effective,prior_count=2,method="TMM",reference=meta$accession[ref],gene_flags=filter,metadata=meta),file.path(o,paste0(slug,"_",mask,"_normalized.rds")),compress="gzip")
    factor_tables[[length(factor_tables)+1L]]<-cbind(meta,population=pop,mask=mask,method="TMM",raw_library=L,factor=nf,effective_library=effective)
    range_nf<-c(range_nf,range(nf));all_errors<-c(all_errors,er)
    for(j in which(nf<.25|nf>4))alert(pop,"TMM_factor",paste(mask,meta$accession[j]),nf[j])
    branch_qc(z,mask,mask=="main")
    if(mask=="main") {
      base_log<-z
      prior<-cpm(x,lib.size=effective,log=TRUE,prior.count=.5)
      stopifnot(max(abs(prior-manual_log(x,effective,.5)))<1e-10)
      sf<-estimateSizeFactorsForMatrix(x,type="ratio");sf<-sf/gm(sf);Le<-sf*gm(L)
      pos<-rowSums(x>0)==ncol(x);stopifnot(sum(pos)>0)
      logs<-log(x[pos,,drop=FALSE]);manual_sf<-exp(apply(sweep(logs,1,rowMeans(logs),"-"),2,median));manual_sf<-manual_sf/gm(manual_sf)
      stopifnot(max(abs(sf-manual_sf))<1e-10)
      ratio<-cpm(x,lib.size=Le,log=TRUE,prior.count=2)
      stopifnot(all(is.finite(ratio)),all(is.finite(prior)),max(abs(ratio-manual_log(x,Le,2)))<1e-10)
      saveRDS(list(TMM_prior0p5=prior,ratio_prior2=ratio,ratio_effective_library=Le,ratio_factor=sf,metadata=meta,gene_flags=filter),file.path(o,paste0(slug,"_method_sensitivities.rds")),compress="gzip")
      branch_qc(prior,"TMM_prior0p5",TRUE);branch_qc(ratio,"ratio_prior2",TRUE)
      diff<-log2(Le/effective)
      for(j in which(abs(diff)>.5))alert(pop,"factor_method_difference",meta$accession[j],diff[j])
      factor_tables[[length(factor_tables)+1L]]<-cbind(meta,population=pop,mask=mask,method="ratio",raw_library=L,factor=sf,effective_library=Le)
      ratio_range<-range(diff);ratio_reference_genes<-sum(pos)
    }
    rms_tables[[length(rms_tables)+1L]]<-cbind(meta,population=pop,mask=mask,RMS_logCPM_change=sqrt(colMeans((z[keep,,drop=FALSE]-base_log[keep,,drop=FALSE])^2)))
    cat(slug,mask,"done\n");flush.console()
  }
  for(branch in setdiff(names(dists),"main")) for(contrast in c("baseline","delta")) {
    rho<-cor(dists$main[[contrast]],dists[[branch]][[contrast]],method="spearman")
    distance_tables[[length(distance_tables)+1L]]<-data.frame(population=pop,branch=branch,contrast=contrast,spearman=rho)
    if(rho<.9)alert(pop,"distance_sensitivity",paste(branch,contrast),rho)
  }
  # Flags at 10/50% are also evaluated without replacing the pre-specified main mask.
  for(threshold in c(6,29)) for(contrast in c("baseline","delta")) {
    z<-if(contrast=="baseline")base_log[,baseline,drop=FALSE] else base_log[,follow,drop=FALSE]-base_log[,baseline,drop=FALSE]
    rho<-cor(dists$main[[contrast]],as.numeric(dist(t(z[n_detect>=threshold,,drop=FALSE]))),method="spearman")
    distance_tables[[length(distance_tables)+1L]]<-data.frame(population=pop,branch=paste0("gene_threshold_",threshold),contrast=contrast,spearman=rho)
    if(rho<.9)alert(pop,"filter_distance_sensitivity",paste(threshold,contrast),rho)
  }
  saveRDS(dists,file.path(o,paste0(slug,"_descriptive_distances.rds")))
  summary_tables[[slug]]<-data.frame(population=pop,genes_all=nrow(main),genes_10pct=sum(n_detect>=6),genes_20pct=sum(keep),genes_50pct=sum(n_detect>=29),genes_all_zero=sum(rowSums(main)==0),TMM_reference=meta$accession[ref],TMM_factor_min=min(range_nf),TMM_factor_max=max(range_nf),ratio_reference_genes=ratio_reference_genes,log2_ratio_TMM_min=ratio_range[1],log2_ratio_TMM_max=ratio_range[2],max_formula_error=max(all_errors))
  rm(main,base_log,x,z,cpraw,prior,ratio,logs,dists);gc()
}
wc(do.call(rbind,factor_tables),"normalization_factors.csv")
wc(do.call(rbind,summary_tables),"normalization_summary.csv")
wc(do.call(rbind,distance_tables),"distance_sensitivities.csv")
wc(do.call(rbind,pc_tables),"baseline_PCA.csv")
wc(do.call(rbind,corr_tables),"PC_technical_correlations.csv")
wc(do.call(rbind,rms_tables),"mask_logCPM_RMS.csv")
wc(if(length(alerts))do.call(rbind,alerts) else data.frame(population=character(),kind=character(),key=character(),value=numeric()),"diagnostic_alerts.csv")
capture.output(sessionInfo(),file=file.path(o,"R_sessionInfo.txt"))
for(topic in c("calcNormFactors","cpm","filterByExpr")) {
  h<-help(topic,package="edgeR");capture.output(tools::Rd2txt(utils:::.getHelpFile(h)),file=file.path(o,paste0("installed_help_",topic,".txt")))
}
wj(list(compute_state="COMPLETE_PENDING_MANUAL_REVIEW",libraries=116,donors=58,genes_preserved=36601,populations=5,masks=6,gate_automatically_approved=FALSE,disease_tests=FALSE,design=design,versions=lapply(c("edgeR","DESeq2","rhdf5"),function(p)list(package=p,version=as.character(packageVersion(p))))),"COMPUTE_REVIEW.json")
cat("H4 computation complete; manual review required\n")

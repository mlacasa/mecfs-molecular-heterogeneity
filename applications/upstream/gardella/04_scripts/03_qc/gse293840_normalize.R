# Deterministic GSE293840 transformation from staged originals; private bulk R.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
work <- normalizePath(args[[1]], winslash="/", mustWork=TRUE)
private_lib <- normalizePath(args[[2]], winslash="/", mustWork=TRUE)
.libPaths(c(private_lib, .Library))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(jsonlite))
stopifnot(startsWith(normalizePath(find.package("edgeR"),winslash="/"), private_lib))

load_inputs <- function(work) {
  root <- file.path(work,"inputs")
  a <- file.path(root,"02_metadata/raw/GSE293840/author_cc2f624_20261110")
  counts <- as.matrix(read.csv(gzfile(file.path(root,"03_data/processed_original/GSE293840/GSE293840_raw_counts_all.csv.gz")),row.names=1,check.names=FALSE))
  meta <- read.delim(file.path(a,"sample_metadata.tsv"),check.names=FALSE)
  meta <- meta[match(colnames(counts),meta$sample_id),]
  stopifnot(identical(meta$sample_id,colnames(counts)),!anyDuplicated(meta$sample_id))
  geo <- read.csv(file.path(root,"02_metadata/raw/GSE293840/sample_metadata_flat.csv"),check.names=FALSE)
  geo$sample_id <- sub(".*Column name in raw_counts_all.csv: ([^ |]+).*", "\\1",geo$description)
  geo <- geo[match(meta$sample_id,geo$sample_id),]
  stopifnot(identical(geo$sample_id,meta$sample_id))
  meta$batch <- factor(trimws(sub(".*batch: ([^|]+).*","\\1",geo$characteristics_ch1)))
  meta$group <- factor(ifelse(meta$phenotype=="MECFS","case","control"),levels=c("control","case"))
  meta$sex <- factor(meta$sex); meta$site <- factor(meta$test_site)
  key <- read.delim(file.path(a,"gencode.biotype.name.key.tsv"),check.names=FALSE)
  stopifnot(!anyDuplicated(key$gene_id),setequal(key$gene_id,rownames(counts)))
  key <- key[match(rownames(counts),key$gene_id),]
  list(counts=counts,meta=meta,key=key)
}

transform_inputs <- function(x) {
  counts <- x$counts; meta <- x$meta; key <- x$key
  raw_cpm <- edgeR::cpm(counts)
  detected <- rowSums(counts >= 10 & raw_cpm >= 1)
  keep5 <- detected >= 5L
  keep10 <- detected >= 10L
  keep_edgeR <- edgeR::filterByExpr(edgeR::DGEList(counts),group=meta$group)
  no_mt_rrna <- !grepl("^MT-",key$gene_name) & !key$gene_type %in% c("rRNA","Mt_rRNA")
  branches <- list(primary_TMM=list(keep=keep5,method="TMM"),
                   strict10_TMM=list(keep=keep10,method="TMM"),
                   edgeR_default_TMM=list(keep=keep_edgeR,method="TMM"),
                   primary_RLE=list(keep=keep5,method="RLE"),
                   no_MT_rRNA_TMM=list(keep=keep5 & no_mt_rrna,method="TMM"))
  result <- lapply(branches,function(b) {
    y <- edgeR::DGEList(counts[b$keep,,drop=FALSE])
    y <- edgeR::calcNormFactors(y,method=b$method)
    stopifnot(all(is.finite(y$samples$norm.factors)),all(y$samples$norm.factors>0))
    lcpm <- edgeR::cpm(y,log=TRUE,prior.count=2)
    stopifnot(all(is.finite(lcpm)),ncol(lcpm)==168L)
    list(logcpm=lcpm,keep=b$keep,factors=y$samples,method=b$method)
  })
  list(branches=result,detection_n=detected)
}

main <- function() {
  run <- jsonlite::read_json(file.path(work,"run.json"),simplifyVector=TRUE)
  stopifnot(run$scientific_gate$gate=="H4",run$purpose=="exploratory")
  x <- load_inputs(work); transformed <- transform_inputs(x)
  out <- file.path(work,"results")
  retention <- x$key
  retention$detected_counts10_cpm1_n <- transformed$detection_n
  retention$all_zero <- rowSums(x$counts)==0
  for (branch in names(transformed$branches)) retention[[paste0("retained_",branch)]] <- transformed$branches[[branch]]$keep
  retention$primary_reason <- ifelse(retention$retained_primary_TMM,"RETAINED",ifelse(retention$all_zero,"ALL_ZERO","DETECTED_IN_FEWER_THAN_5_LIBRARIES"))
  write.csv(retention,gzfile(file.path(out,"gene_retention_all60708.csv.gz")),row.names=FALSE)
  summary <- list(run_id=run$run_id,n_input_samples=ncol(x$counts),n_retained_samples=ncol(x$counts),n_sample_exclusions=0L,
                  n_input_genes=nrow(x$counts),prior_count=2,branches=list(),
                  scale="log2 CPM; no per-group SD standardization; no downsampling")
  pcs <- list()
  for (branch in names(transformed$branches)) {
    b <- transformed$branches[[branch]]
    factors <- cbind(sample_id=x$meta$sample_id,group=x$meta$group,site=x$meta$site,batch=x$meta$batch,b$factors)
    write.csv(factors,file.path(out,paste0(branch,"_factors.csv")),row.names=FALSE)
    summary$branches[[branch]] <- list(n_genes=nrow(b$logcpm),method=b$method,
           norm_factor_range=range(b$factors$norm.factors),n_samples=ncol(b$logcpm))
    # All genes of each fixed branch; no supervised or top-variable selection.
    pc <- prcomp(t(b$logcpm),center=TRUE,scale.=FALSE,rank.=5)
    pct <- pc$sdev^2/sum(pc$sdev^2)
    pcframe <- cbind(x$meta[,c("sample_id","group","sex","site","batch","age")],pc$x[,1:5])
    write.csv(pcframe,file.path(out,paste0(branch,"_PCA.csv")),row.names=FALSE)
    pcs[[branch]] <- list(fraction_variance=pct[1:5],data=pcframe)
    pdf(file.path(out,paste0(branch,"_PCA.pdf")),width=10,height=4.5)
    par(mfrow=c(1,2))
    colors <- c(control="#377eb8",case="#e41a1c")
    plot(pc$x[,1:2],col=colors[x$meta$group],pch=as.integer(x$meta$site)+14,
         xlab=sprintf("PC1 %.1f%%",100*pct[1]),ylab=sprintf("PC2 %.1f%%",100*pct[2]),main=branch)
    legend("topright",legend=levels(x$meta$group),col=colors,pch=16,bty="n")
    boxplot(b$factors$norm.factors~x$meta$group,ylab="Normalization factor",main=branch,col=c("#a6cee3","#fbb4ae"))
    dev.off()
  }
  primary <- transformed$branches$primary_TMM$logcpm
  rle <- transformed$branches$primary_RLE$logcpm
  summary$TMM_RLE_per_sample_logCPM_shift_range <- range(colMeans(primary-rle))
  summary$note <- "Gene filters change the analysis universe, not original files or sample N. Technical/sampling assumptions require sensitivity. PCA is diagnostic, not subtype evidence."
  jsonlite::write_json(summary,file.path(out,"normalization_summary.json"),auto_unbox=TRUE,pretty=TRUE)
  saveRDS(list(meta=x$meta,key=x$key,transformed=transformed,pcs=pcs),file.path(out,"normalization_bundle.rds"),compress="xz")
  params <- jsonlite::read_json(file.path(work,"parameters.yaml"))
  params$analysis_parameters <- list(count_detection=10,raw_cpm_detection=1,min_libraries_primary=5,
                 sensitivity_min_libraries=10,edgeR_filter_sensitivity="filterByExpr(group=diagnosis), defaults",
                 normalization=c("TMM","RLE"),logCPM_prior_count=2,samples_excluded=0,PCA="all retained genes, no scaling, diagnostic")
  jsonlite::write_json(params,file.path(work,"parameters.yaml"),auto_unbox=TRUE,pretty=TRUE)
  capture.output(sessionInfo(),file=file.path(work,"session_info.txt"),append=TRUE)
  print(summary)
}

if (sys.nframe()==0L) main()

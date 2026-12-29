# D071: expectation over within-tie permutations of GSVA 2.4.9's walk.
# Retain floor(mean rank)^alpha weights; use unfloored mean positional rank.
ssgsea_tie_average<-function(x,sets,alpha=.25) {
  stopifnot(is.matrix(x),is.numeric(x),nrow(x)>1,ncol(x)>0,all(is.finite(x)),
            !is.null(rownames(x)),!anyNA(rownames(x)),!anyDuplicated(rownames(x)),
            length(sets)>0,!is.null(names(sets)),!anyDuplicated(names(sets)),
            length(alpha)==1L,is.finite(alpha),alpha>=0)
  n<-nrow(x)
  r<-vapply(seq_len(ncol(x)),function(j)rank(x[,j],ties.method='average'),numeric(n))
  weights<-floor(r)^alpha
  ans<-matrix(NA_real_,length(sets),ncol(x),dimnames=list(names(sets),colnames(x)))
  for(a in seq_along(sets)) {
    genes<-sort(sets[[a]],method='radix')
    stopifnot(length(genes)>0,length(genes)<n,!anyNA(genes),!anyDuplicated(genes),all(genes%in%rownames(x)))
    ix<-match(genes,rownames(x));rr<-r[ix,,drop=FALSE];ww<-weights[ix,,drop=FALSE]
    ans[a,]<-colSums(ww*rr)/colSums(ww)-(n*(n+1)/2-colSums(rr))/(n-length(ix))
  }
  stopifnot(all(is.finite(ans)));ans
}

tie_average_checks<-function() {
  # Enumerate orders independently; integrate a cumulative walk, not the formula.
  permutations<-function(v) {
    if(length(v)==1L)return(list(v))
    unlist(lapply(seq_along(v),function(i)lapply(permutations(v[-i]),function(z)c(v[i],z))),recursive=FALSE)
  }
  walk_order<-function(x,genes,ord,alpha) {
    hit<-names(x)[ord]%in%genes;w<-as.integer(rank(x,ties.method='average'))[ord]^alpha
    sum(cumsum(ifelse(hit,w/sum(w[hit]),-1/sum(!hit))))
  }
  patterns<-list(mixed=c(0,0,0,1,1,2),all_tied=rep(0,6),negative=c(-2,-2,0,0,0,7),untied=1:6)
  sets<-unlist(lapply(1:5,function(k)combn(paste0('g',1:6),k,simplify=FALSE)),recursive=FALSE);names(sets)<-paste0('set',seq_along(sets))
  maximum<-0;comparisons<-0L;walks<-0L
  for(p in patterns) {
    names(p)<-paste0('g',1:6);x<-matrix(p,ncol=1,dimnames=list(names(p),'sample'))
    orders<-permutations(seq_along(p));orders<-Filter(function(ord)all(diff(p[ord])<=0),orders)
    for(alpha in c(0,.25,1)) {
      got<-ssgsea_tie_average(x,sets,alpha)[,1]
      expected<-vapply(sets,function(gs)mean(vapply(orders,function(ord)walk_order(p,gs,ord,alpha),0.0)),0.0)
      maximum<-max(maximum,max(abs(got-expected)));comparisons<-comparisons+length(sets);walks<-walks+length(sets)*length(orders)
    }
  }
  stopifnot(maximum<1e-9)
  set.seed(2026111471)
  x<-matrix(sample(0:12,41*5,replace=TRUE),41,5,dimnames=list(paste0('g',1:41),paste0('s',1:5)));x[41,]<-5
  gs<-list(A=paste0('g',1:10),B=paste0('g',20:35));z<-ssgsea_tie_average(x,gs)
  errors<-c(max(abs(z-ssgsea_tie_average(x[41:1,],gs))),max(abs(z-ssgsea_tie_average(x[sample(41),],lapply(gs,rev)))),max(abs(z-ssgsea_tie_average(log1p(x),gs))),max(abs(z[,5:1]-ssgsea_tie_average(x[,5:1],gs))))
  stopifnot(max(errors)<1e-9,max(abs(ssgsea_tie_average(x*0,gs)))<1e-9)
  u<-matrix(unlist(lapply(1:5,function(j)sample(1:41))),41,5,dimnames=dimnames(x))
  standard<-GSVA::gsva(GSVA::ssgseaParam(u,gs,minSize=10,alpha=.25,normalize=FALSE,checkNA='yes',use='all.obs',verbose=FALSE),verbose=FALSE,BPPARAM=BiocParallel::SerialParam(progressbar=FALSE))
  agreement<-max(abs(ssgsea_tie_average(u,gs)-standard));stopifnot(agreement<1e-9)
  invalid<-list({v<-x;v[1,1]<-NA_real_;list(x=v,gs=gs)},{v<-x;v[1,1]<-Inf;list(x=v,gs=gs)},{v<-x;rownames(v)[1]<-rownames(v)[2];list(x=v,gs=gs)},list(x=x,gs=list(empty=character())),list(x=x,gs=list(full=rownames(x))),list(x=x,gs=list(dup=c('g1','g1'))),list(x=x,gs=list(missing='not_in_matrix')))
  stopifnot(all(vapply(invalid,function(a)inherits(try(ssgsea_tie_average(a$x,a$gs),silent=TRUE),'try-error'),TRUE)))
  list(seed=2026111471,exhaustive_set_comparisons=comparisons,enumerated_walks=walks,enumeration_max_error=maximum,invariance_max_error=max(errors),untied_GSVA_max_error=agreement,all_tied_zero=TRUE,constant_row_retained=TRUE,invalid_inputs_rejected=length(invalid),passed=TRUE)
}

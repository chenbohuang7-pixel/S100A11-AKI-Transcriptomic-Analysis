# Real UMI input only. R performs statistics; Python handles all plotting.
suppressPackageStartupMessages({library(edgeR);library(jsonlite)})
root<-normalizePath(commandArgs(trailingOnly=TRUE)[1]);out<-file.path(root,'results');dir.create(out,showWarnings=FALSE,recursive=TRUE)
settings<-fromJSON(file.path(root,'settings.json'));provenance<-fromJSON(file.path(root,'data/provenance.json'))
stopifnot(identical(provenance$source,'genuine_CellRanger_UMI'),isTRUE(provenance$integer_validation),isTRUE(provenance$count_conservation))
for(n in names(provenance$pseudobulk_sha256)) {
  # SHA verification is performed by the Python checkpoint/aggregate stage.
  stopifnot(file.exists(file.path(root,'data',n)))
}
models<-settings$models;gene<-settings$gene;minpairs<-settings$min_pairs_per_model
write_tab<-function(x,n)write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
read_ct<-function(n){x<-as.matrix(read.csv(gzfile(file.path(root,'data',n)),row.names=1,check.names=FALSE));stopifnot(!anyNA(x),all(is.finite(x)),all(x>=0),all(abs(x-round(x))<1e-8),!anyDuplicated(rownames(x)));x}
fit_model<-function(ct,md,design,groups,prefix){
  stopifnot(nrow(design)>ncol(design),qr(design)$rank==ncol(design),!anyDuplicated(md$pb_id))
  y<-DGEList(ct[,md$pb_id,drop=FALSE]);stopifnot(all(y$samples$lib.size>0))
  keep<-filterByExpr(y,group=groups,min.count=10,min.total.count=15)
  stopifnot(sum(keep)>10);y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y,method='TMM')
  y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE)
  write.csv(cpm(y,log=TRUE,prior.count=2),file.path(out,paste0(prefix,'_logCPM.csv')))
  write.csv(design,file.path(out,paste0(prefix,'_design.csv')))
  write_tab(cbind(md,y$samples[,c('lib.size','norm.factors')]),paste0(prefix,'_libraries'))
  write_tab(data.frame(gene=rownames(ct),retained=keep),paste0(prefix,'_gene_filter'))
  saveRDS(list(y=y,fit=fit,design=design,metadata=md),file.path(out,paste0(prefix,'_fit.rds')))
  list(y=y,fit=fit)
}
empty<-function(model,comparison,status){data.frame(model=model,contrast=comparison,gene=gene,logFC=NA_real_,PValue=NA_real_,FDR=NA_real_,status=status,n_pairs=0L)}
test<-function(f,v,name,model,n_pairs=0L){
  q<-glmQLFTest(f$fit,contrast=v);tt<-topTags(q,n=Inf,sort.by='none',adjust.method='BH')$table
  tt$gene<-rownames(tt);write_tab(tt,paste0(name,'_all_genes'))
  if(!gene%in%rownames(tt))return(empty(model,name,'target_gene_filtered'))
  z<-tt[gene,,drop=FALSE];lfc<-if('logFC'%in%colnames(z))z$logFC else NA_real_
  data.frame(model=model,contrast=name,gene=gene,logFC=lfc,PValue=z$PValue,FDR=z$FDR,status='tested',n_pairs=n_pairs)
}
ct<-read_ct('state_counts.csv.gz');meta<-read.csv(file.path(root,'data/state_metadata.csv'),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(meta$pb_id),setequal(meta$pb_id,colnames(ct)))
check_pairs<-split(meta,meta$sample)
stopifnot(all(vapply(check_pairs,function(z)nrow(z)==2L && setequal(z$state,c('OtherPT','Target')) && length(unique(z$condition))==1L,logical(1))))
meta$passes_state_cells<-meta$n_cells>=settings$min_cells_per_state & meta$library_size>0
eligible_samples<-names(which(tapply(meta$passes_state_cells,meta$sample,all)))
meta$paired_eligible<-meta$sample%in%eligible_samples
write_tab(meta,'state_library_eligibility')
pm<-meta[meta$condition%in%models & meta$paired_eligible,]
npairs<-sapply(models,function(m)length(unique(pm$sample[pm$condition==m])))
eligible_models<-models[npairs>=minpairs];pm<-pm[pm$condition%in%eligible_models,]
pr<-lapply(models,function(m)empty(m,paste0('Target_vs_OtherPT_',m),'insufficient_sample_pairs'));names(pr)<-models
paired_summary<-list(eligible_models=eligible_models,pairs_per_model=as.list(npairs),minimum_pairs_required=minpairs)
if(length(eligible_models)){
  pm$sample<-factor(pm$sample);base<-model.matrix(~0+sample,pm)
  slopes<-sapply(eligible_models,function(m)as.numeric(pm$state=='Target' & pm$condition==m))
  if(is.null(dim(slopes)))slopes<-matrix(slopes,ncol=1)
  colnames(slopes)<-paste0('Target_',eligible_models);design<-cbind(base,slopes);rownames(design)<-pm$pb_id
  f<-fit_model(ct,pm,design,interaction(pm$condition,pm$state,drop=TRUE),'paired')
  for(m in eligible_models){v<-rep(0,ncol(design));v[match(paste0('Target_',m),colnames(design))]<-1;pr[[m]]<-test(f,v,paste0('Target_vs_OtherPT_',m),m,npairs[m])}
  v<-rep(0,ncol(design));v[match(paste0('Target_',eligible_models),colnames(design))]<-1/length(eligible_models)
  write_tab(test(f,v,'Target_equal_model_average','eligible_models_average',length(unique(pm$sample))),'target_paired_average')
  if(length(eligible_models)>1){
    contrasts<-sapply(eligible_models[-1],function(m){v<-rep(0,ncol(design));v[match(paste0('Target_',m),colnames(design))]<-1;v[match(paste0('Target_',eligible_models[1]),colnames(design))]<- -1;v})
    write_tab(test(f,contrasts,'Target_model_heterogeneity','heterogeneity'),'target_heterogeneity')
  }
  paired_summary$n_libraries<-nrow(pm);paired_summary$n_samples<-length(unique(pm$sample));paired_summary$residual_df<-nrow(design)-ncol(design)
  loo<-list()
  if(length(eligible_models)>1)for(m in eligible_models){
    mm<-pm[pm$condition!=m,];mm$sample<-droplevels(mm$sample);mm$state<-factor(mm$state,levels=c('OtherPT','Target'))
    ds<-model.matrix(~sample+state,mm);rownames(ds)<-mm$pb_id
    ff<-fit_model(ct,mm,ds,interaction(mm$condition,mm$state,drop=TRUE),paste0('LOO_',m))
    v<-rep(0,ncol(ds));v[match('stateTarget',colnames(ds))]<-1
    loo[[m]]<-test(ff,v,paste0('LOO_without_',m),m,length(unique(mm$sample)))
  }
  if(length(loo))write_tab(do.call(rbind,loo),'target_leave_one_model_out')
}
pr<-do.call(rbind,pr);pr$BH_target_model_family<-p.adjust(pr$PValue,method='BH',n=length(models));write_tab(pr,'S100a11_paired_by_model')
act<-read_ct('allPT_counts.csv.gz');am<-read.csv(file.path(root,'data/allPT_metadata.csv'),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(am$sample),setequal(am$sample,colnames(act)))
am$pb_id<-am$sample;am<-am[am$condition%in%c(settings$control,models),]
nc<-table(am$condition);ok<-models[sapply(models,function(m)sum(am$condition==m)>=minpairs)]
ar<-lapply(models,function(m)empty(m,paste0('allPT_',m,'_vs_Control'),'insufficient_samples'));names(ar)<-models
if(sum(am$condition==settings$control)>=minpairs && length(ok)){
  am<-am[am$condition%in%c(settings$control,ok),];am$condition<-factor(am$condition,levels=c(settings$control,ok))
  ds<-model.matrix(~0+condition,am);rownames(ds)<-am$pb_id
  af<-fit_model(act,am,ds,am$condition,'allPT')
  for(m in ok){v<-rep(0,ncol(ds));v[match(paste0('condition',m),colnames(ds))]<-1;v[1]<- -1;ar[[m]]<-test(af,v,paste0('allPT_',m,'_vs_Control'),m)}
}
ar<-do.call(rbind,ar);ar$BH_target_model_family<-p.adjust(ar$PValue,method='BH',n=length(models));write_tab(ar,'S100a11_allPT_vs_Control')
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
write_json(list(gene=gene,paired=paired_summary,allPT_samples_per_condition=as.list(nc),
 multiple_testing=list(target_family='Four target-model contrasts separately for paired and allPT panels; unavailable tests retained in family size',
 genome_wide='BH over all retained genes separately within each contrast'),
 limitations=c('n=2 per model limits inference','Shared dispersion assumptions','Same-data state/gene selection is not independent validation',
 'OtherPT is a heterogeneous comparator','AllPT injury effect may reflect cell-state proportions','No equivalence or causal claim'),
 no_fabricated_pvalues=TRUE),file.path(out,'analysis_summary.json'),pretty=TRUE,auto_unbox=TRUE)

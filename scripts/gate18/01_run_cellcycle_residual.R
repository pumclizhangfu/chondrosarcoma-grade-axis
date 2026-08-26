#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(ggplot2); library(digest); library(jsonlite)})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(180018)
root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root,"results/gate18"); fig_dir <- file.path(root,"figures/gate18")
dir.create(res_dir,recursive=TRUE,showWarnings=FALSE); dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)
save_png <- function(filename,p,w,h){png(filename,width=w,height=h,units="in",res=300,type="cairo");print(p);dev.off()}

dev_expr_file <- file.path(root,"results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
dev_meta_file <- file.path(root,"results/gate4/emtab7264_G2_G3_development_sample_map.tsv")
ext_expr_file <- file.path(root,"results/gate17/gate17_external_full_gene_log2cpm.tsv.gz")
ext_meta_file <- file.path(root,"results/gate6/gate6_external_evaluated_predictions.tsv")
gmt_file <- file.path(root,"config/msigdb_hallmark_v2026.1.Hs.symbols.gmt")
lock_file <- file.path(root,"config/gate18_cellcycle_residual_lock.tsv")
palette_file <- file.path(root,"config/gate18_published_palette.tsv")
inputs <- c(dev_expr_file,dev_meta_file,ext_expr_file,ext_meta_file,gmt_file,lock_file,palette_file)
stopifnot(all(file.exists(inputs)))

read_matrix <- function(path,first){x<-read.delim(gzfile(path),check.names=FALSE);rownames(x)<-x[[1]];m<-as.matrix(x[,-1,drop=FALSE]);storage.mode(m)<-"double";m}
dev_expr <- read_matrix(dev_expr_file,"gene_symbol")
ext_expr <- read_matrix(ext_expr_file,"")
dev_meta <- read.delim(dev_meta_file,check.names=FALSE)
ext_meta <- read.delim(ext_meta_file,check.names=FALSE)
core12 <- c("ASPM","CCNA2","CDCA8","CENPE","CENPF","CKAP2L","DEPDC1","KIF20A","NUSAP1","PLK1","SGO1","TOP2A")

gmt_lines <- strsplit(readLines(gmt_file,warn=FALSE),"\t",fixed=TRUE)
gmt <- setNames(lapply(gmt_lines,function(x)x[-c(1,2)]),vapply(gmt_lines,`[`,character(1),1))
e2f <- unique(gmt[["HALLMARK_E2F_TARGETS"]]); g2m <- unique(gmt[["HALLMARK_G2M_CHECKPOINT"]])
stopifnot(length(e2f)==200L,length(g2m)==200L)

gene_z_mean <- function(expr,genes,samples){g<-intersect(genes,rownames(expr));m<-expr[g,samples,drop=FALSE];ok<-apply(m,1,sd)>0;z<-t(scale(t(m[ok,,drop=FALSE])));list(score=colMeans(z),covered=sum(ok),requested=length(genes),genes=rownames(z))}
build_scores <- function(expr,meta,grade_col,cohort){
  s<-meta$sample_id
  core<-gene_z_mean(expr,core12,s); a<-gene_z_mean(expr,e2f,s); b<-gene_z_mean(expr,g2m,s)
  e2fz<-as.numeric(scale(a$score));g2mz<-as.numeric(scale(b$score));cc<-(e2fz+g2mz)/2
  residual<-residuals(lm(core$score~cc))
  tab<-data.frame(sample_id=s,cohort=cohort,grade=meta[[grade_col]],center=if("center"%in%names(meta))meta$center else NA_character_,
                  core12_score=core$score,e2f_score=a$score,g2m_score=b$score,e2f_z=e2fz,g2m_z=g2mz,
                  composite_cell_cycle=cc,residual_core12=as.numeric(residual))
  coverage<-data.frame(cohort=cohort,set=c("core12","HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT"),
                       requested=c(core$requested,a$requested,b$requested),covered_variable=c(core$covered,a$covered,b$covered))
  list(scores=tab,coverage=coverage)
}
d<-build_scores(dev_expr,dev_meta,"grade_binary","E-MTAB-7264")
e<-build_scores(ext_expr,ext_meta,"grade_canonical","GSE299759")
scores<-rbind(d$scores,e$scores);coverage<-rbind(d$coverage,e$coverage)
write.table(scores,file.path(res_dir,"gate18_sample_scores.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(coverage,file.path(res_dir,"gate18_gene_set_coverage.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

resid_summary <- do.call(rbind,lapply(split(scores,scores$cohort),function(x){
  f<-lm(core12_score~composite_cell_cycle,data=x)
  data.frame(cohort=x$cohort[1],n=nrow(x),slope=coef(f)[2],r_squared=summary(f)$r.squared,
             pearson_r=cor(x$core12_score,x$composite_cell_cycle),residual_sd=sd(x$residual_core12))
}))
write.table(resid_summary,file.path(res_dir,"gate18_residualization_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

partial_r2 <- function(full,reduced){(deviance(reduced)-deviance(full))/deviance(reduced)}
fit_grade <- function(x,outcome,adjusted){
  z<-as.numeric(scale(x[[outcome]])); grade<-factor(x$grade,levels=c("G2","G3"))
  if(adjusted){center<-factor(x$center);full<-lm(z~center+grade);red<-lm(z~center)}else{full<-lm(z~grade);red<-lm(z~1)}
  co<-summary(full)$coefficients["gradeG3",];ci<-confint(full,"gradeG3")
  data.frame(standardized_beta=co["Estimate"],se=co["Std. Error"],t=co["t value"],p=co["Pr(>|t|)"],
             ci_low=ci[1],ci_high=ci[2],partial_r2=partial_r2(full,red),adjusted_for=if(adjusted)"center"else"none")
}
outcomes<-c("core12_score","composite_cell_cycle","residual_core12")
models<-do.call(rbind,lapply(unique(scores$cohort),function(cohort){
  x<-scores[scores$cohort==cohort,];adjusted<-cohort=="E-MTAB-7264"
  do.call(rbind,lapply(outcomes,function(o){y<-fit_grade(x,o,adjusted);y$cohort<-cohort;y$outcome<-o;y}))
}))
models$p_bh_cohort<-ave(models$p,models$cohort,FUN=function(x)p.adjust(x,"BH"))

# Patient-level stratified bootstrap; grade remains represented in every draw.
B<-2000L
boot_rows<-list();k<-1L
for(cohort in unique(scores$cohort)){
  x<-scores[scores$cohort==cohort,]; adjusted<-cohort=="E-MTAB-7264"
  by_grade<-split(seq_len(nrow(x)),x$grade)
  for(o in outcomes){
    vals<-matrix(NA_real_,nrow=B,ncol=2,dimnames=list(NULL,c("beta","partial_r2")))
    for(b in seq_len(B)){
      idx<-unlist(lapply(by_grade,function(ii)sample(ii,length(ii),replace=TRUE)),use.names=FALSE)
      z<-try(fit_grade(x[idx,,drop=FALSE],o,adjusted),silent=TRUE)
      if(!inherits(z,"try-error")){vals[b,]<-c(z$standardized_beta,z$partial_r2)}
    }
    boot_rows[[k]]<-data.frame(cohort=cohort,outcome=o,iteration=seq_len(B),beta=vals[,1],partial_r2=vals[,2]);k<-k+1L
  }
}
boot<-do.call(rbind,boot_rows)
write.table(boot,gzfile(file.path(res_dir,"gate18_bootstrap_distribution.tsv.gz")),sep="\t",quote=FALSE,row.names=FALSE)
boot_ci<-do.call(rbind,lapply(split(boot,list(boot$cohort,boot$outcome),drop=TRUE),function(x){
  data.frame(cohort=x$cohort[1],outcome=x$outcome[1],valid=sum(complete.cases(x[,c("beta","partial_r2")])),
             beta_boot_low=quantile(x$beta,.025,na.rm=TRUE),beta_boot_high=quantile(x$beta,.975,na.rm=TRUE),
             partial_r2_low=quantile(x$partial_r2,.025,na.rm=TRUE),partial_r2_high=quantile(x$partial_r2,.975,na.rm=TRUE))
}))
models<-merge(models,boot_ci,by=c("cohort","outcome"),all.x=TRUE)
models$outcome_label<-c(core12_score="Raw core12",composite_cell_cycle="Cell-cycle composite",residual_core12="Residual core12")[models$outcome]
write.table(models,file.path(res_dir,"gate18_grade_association_results.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

attenuation<-do.call(rbind,lapply(split(models,models$cohort),function(x){
  raw<-x$standardized_beta[x$outcome=="core12_score"];res<-x$standardized_beta[x$outcome=="residual_core12"]
  data.frame(cohort=x$cohort[1],raw_beta=raw,residual_beta=res,absolute_reduction=raw-res,
             relative_attenuation=1-res/raw,residual_bh=x$p_bh_cohort[x$outcome=="residual_core12"])
}))
write.table(attenuation,file.path(res_dir,"gate18_attenuation_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Nicolle Fig.4f coefficient-forest grammar.
forest<-models[,c("cohort","outcome","outcome_label","standardized_beta","ci_low","ci_high","p_bh_cohort","partial_r2","partial_r2_low","partial_r2_high")]
forest$outcome_label<-factor(forest$outcome_label,levels=rev(c("Raw core12","Cell-cycle composite","Residual core12")))
write.table(forest,file.path(res_dir,"gate18_coefficient_forest_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p1<-ggplot(forest,aes(standardized_beta,outcome_label,color=cohort))+
  geom_vline(xintercept=0,linetype=2,color="#BEBEBE",linewidth=.4)+
  geom_errorbarh(aes(xmin=ci_low,xmax=ci_high),position=position_dodge(width=.45),height=0,linewidth=.55)+
  geom_point(position=position_dodge(width=.45),size=2.5)+
  scale_color_manual(values=c("E-MTAB-7264"="#1F78B4","GSE299759"="#E31A1C"))+
  labs(x="Standardized G3 coefficient (95% CI)",y=NULL,color=NULL)+theme_classic(base_size=10)+theme(legend.position="top")
save_png(file.path(fig_dir,"G18_F01_raw_cycle_residual_forest.png"),p1,7.2,4.5)
ggsave(file.path(fig_dir,"G18_F01_raw_cycle_residual_forest.pdf"),p1,width=7.2,height=4.5,device=cairo_pdf,bg="white")

# Nicolle Fig.4c-d grouped boxplot grammar with every observation.
box<-scores[,c("sample_id","cohort","grade","residual_core12")]
box$grade<-factor(box$grade,levels=c("G2","G3"))
write.table(box,file.path(res_dir,"gate18_residual_boxplot_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p2<-ggplot(box,aes(grade,residual_core12,fill=grade))+
  geom_boxplot(width=.58,color="#000000",linewidth=.6,outlier.shape=NA)+
  geom_jitter(width=.12,shape=21,color="#000000",size=1.5,stroke=.25,alpha=.82)+
  scale_fill_manual(values=c(G2="#1F78B4",G3="#E31A1C"),guide="none")+
  facet_wrap(~cohort,scales="free_y")+labs(x=NULL,y="Residual core12 score")+theme_classic(base_size=10)+theme(strip.background=element_blank())
save_png(file.path(fig_dir,"G18_F02_residual_core12_by_grade.png"),p2,7.2,4.3)
ggsave(file.path(fig_dir,"G18_F02_residual_core12_by_grade.pdf"),p2,width=7.2,height=4.3,device=cairo_pdf,bg="white")

res_mod<-models[models$outcome=="residual_core12",]
recurrent<-all(res_mod$standardized_beta>0 & res_mod$p_bh_cohort<.05)
status<-if(recurrent)"PASS_RECURRENT_RESIDUAL_GRADE_INFORMATION" else if(all(res_mod$p_bh_cohort>=.05))"COMPLETE_CORE_SIGNAL_LARGELY_CELL_CYCLE_LINKED" else "COMPLETE_MIXED_RESIDUAL_GRADE_INFORMATION"
summary<-data.frame(item=c("gate_status","development_n","external_n","bootstrap_iterations_per_model","residual_recurrent",
                           "development_raw_beta","development_residual_beta","development_residual_bh",
                           "external_raw_beta","external_residual_beta","external_residual_bh"),
                    value=c(status,sum(scores$cohort=="E-MTAB-7264"),sum(scores$cohort=="GSE299759"),B,recurrent,
                            models$standardized_beta[models$cohort=="E-MTAB-7264"&models$outcome=="core12_score"],
                            models$standardized_beta[models$cohort=="E-MTAB-7264"&models$outcome=="residual_core12"],
                            models$p_bh_cohort[models$cohort=="E-MTAB-7264"&models$outcome=="residual_core12"],
                            models$standardized_beta[models$cohort=="GSE299759"&models$outcome=="core12_score"],
                            models$standardized_beta[models$cohort=="GSE299759"&models$outcome=="residual_core12"],
                            models$p_bh_cohort[models$cohort=="GSE299759"&models$outcome=="residual_core12"]))
write.table(summary,file.path(res_dir,"gate18_gate_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE);writeLines(status,file.path(res_dir,"gate18_status.txt"))

manifest<-data.frame(figure_id=rep(c("G18_F01","G18_F02"),each=2),
 file=c("G18_F01_raw_cycle_residual_forest.png","G18_F01_raw_cycle_residual_forest.pdf","G18_F02_residual_core12_by_grade.png","G18_F02_residual_core12_by_grade.pdf"),
 plot_type=rep(c("coefficient forest plot","grouped boxplot with all observations"),each=2),
 published_source=rep(c("Nicolle et al. Nature Communications 2019 Fig.4f","Nicolle et al. Nature Communications 2019 Fig.4c-d"),each=2),
 palette_file="config/gate18_published_palette.tsv",source_table=rep(c("results/gate18/gate18_coefficient_forest_source.tsv","results/gate18/gate18_residual_boxplot_source.tsv"),each=2),status="GENERATED_BY_LOCKED_CONTRACT")
write.table(manifest,file.path(res_dir,"gate18_figure_provenance_manifest.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
fp<-data.frame(file=inputs,bytes=file.info(inputs)$size,sha256=vapply(inputs,digest,character(1),algo="sha256",file=TRUE))
write.table(fp,file.path(res_dir,"gate18_input_fingerprints.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write_json(list(timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),R=R.version.string,MSigDB="2026.1.Hs",bootstrap_seed=180018L,B=B),file.path(res_dir,"gate18_environment.json"),pretty=TRUE,auto_unbox=TRUE)
cat(status,"\n")

#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(digest))
options(stringsAsFactors=FALSE)
root<-normalizePath(".",mustWork=TRUE);res<-file.path(root,"results/gate18");fig<-file.path(root,"figures/gate18")
checks<-list();add<-function(name,observed,expected,tol=0){pass<-if(is.numeric(observed)&&is.numeric(expected))length(observed)==length(expected)&&all(abs(observed-expected)<=tol)else identical(as.character(observed),as.character(expected));checks[[length(checks)+1L]]<<-data.frame(check=name,observed=paste(observed,collapse=";"),expected=paste(expected,collapse=";"),status=ifelse(pass,"PASS","FAIL"))}
s<-read.delim(file.path(res,"gate18_sample_scores.tsv"),check.names=FALSE)
add("development_n",sum(s$cohort=="E-MTAB-7264"),56);add("external_n",sum(s$cohort=="GSE299759"),47)
cov<-read.delim(file.path(res,"gate18_gene_set_coverage.tsv"))
add("core12_coverage",cov$covered_variable[cov$set=="core12"],c(12,12))
add("hallmark_requested_200",cov$requested[cov$set!="core12"],rep(200,4))
add("hallmark_coverage_min_190",all(cov$covered_variable[cov$set!="core12"]>=190),TRUE)
add("composite_formula_replay",s$composite_cell_cycle,(s$e2f_z+s$g2m_z)/2,1e-14)
for(co in unique(s$cohort)){
 x<-s[s$cohort==co,]
 add(paste0("residual_orthogonal_",co),cor(x$residual_core12,x$composite_cell_cycle),0,1e-12)
 add(paste0("residual_mean_zero_",co),mean(x$residual_core12),0,1e-12)
}
m<-read.delim(file.path(res,"gate18_grade_association_results.tsv"),check.names=FALSE)
add("six_models",nrow(m),6)
for(co in unique(m$cohort)){idx<-m$cohort==co;add(paste0("BH_replay_",co),m$p_bh_cohort[idx],p.adjust(m$p[idx],"BH"),1e-14)}
fit_replay<-function(x,outcome,adjusted){z<-as.numeric(scale(x[[outcome]]));grade<-factor(x$grade,levels=c("G2","G3"));if(adjusted){center<-factor(x$center);f<-lm(z~center+grade);r<-lm(z~center)}else{f<-lm(z~grade);r<-lm(z~1)};c(beta=coef(f)["gradeG3"],pr2=(deviance(r)-deviance(f))/deviance(r))}
for(co in unique(s$cohort))for(o in c("core12_score","composite_cell_cycle","residual_core12")){
 x<-s[s$cohort==co,];z<-fit_replay(x,o,co=="E-MTAB-7264");obs<-m[m$cohort==co&m$outcome==o,]
 add(paste0("beta_replay_",co,"_",o),obs$standardized_beta,unname(z[1]),1e-12)
 add(paste0("partialR2_replay_",co,"_",o),obs$partial_r2,unname(z[2]),1e-12)
}
boot<-read.delim(gzfile(file.path(res,"gate18_bootstrap_distribution.tsv.gz")))
add("bootstrap_rows",nrow(boot),12000);add("bootstrap_all_valid",sum(complete.cases(boot[,c("beta","partial_r2")])),12000)
resm<-m[m$outcome=="residual_core12",]
add("residual_not_FDR_significant_both",all(resm$p_bh_cohort>=.05),TRUE)
att<-read.delim(file.path(res,"gate18_attenuation_summary.tsv"))
add("attenuation_over_60pct_both",all(att$relative_attenuation>.60),TRUE)
src<-readLines(file.path(root,"scripts/gate18/01_run_cellcycle_residual.R"));resid_line<-grep("residual<-residuals",src,value=TRUE)
add("grade_excluded_from_residualization",length(resid_line)==1&&grepl("core\\$score~cc",resid_line)&&!grepl("grade",resid_line),TRUE)
figs<-c("G18_F01_raw_cycle_residual_forest.png","G18_F01_raw_cycle_residual_forest.pdf","G18_F02_residual_core12_by_grade.png","G18_F02_residual_core12_by_grade.pdf")
add("all_figures_nonempty",all(file.exists(file.path(fig,figs))&file.info(file.path(fig,figs))$size>1000),TRUE)
fm<-read.delim(file.path(res,"gate18_figure_provenance_manifest.tsv"));add("published_figure_provenance",nrow(fm)==4&&all(grepl("Nicolle",fm$published_source)),TRUE)
fp<-read.delim(file.path(res,"gate18_input_fingerprints.tsv"),check.names=FALSE);ok<-all(file.exists(fp$file))&&all(file.info(fp$file)$size==fp$bytes)&&all(vapply(fp$file,digest,character(1),algo="sha256",file=TRUE)==fp$sha256);add("input_fingerprints_replay",ok,TRUE)
audit<-do.call(rbind,checks);write.table(audit,file.path(res,"gate18_independent_replay_audit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
if(any(audit$status!="PASS")){print(audit[audit$status!="PASS",]);stop("Gate18 replay failed")};cat("PASS",nrow(audit),"of",nrow(audit),"independent checks\n")

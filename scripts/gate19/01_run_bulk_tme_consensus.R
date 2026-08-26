#!/usr/bin/env Rscript
.libPaths(c(file.path(normalizePath(".",mustWork=TRUE),".Rlib/gate19"),.libPaths()))
suppressPackageStartupMessages({library(MCPcounter);library(xCell);library(EPIC);library(ggplot2);library(digest);library(jsonlite)})
options(stringsAsFactors=FALSE,scipen=999);set.seed(190019)
root<-normalizePath(".",mustWork=TRUE);res<-file.path(root,"results/gate19");fig<-file.path(root,"figures/gate19")
dir.create(res,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
save_png<-function(f,p,w,h){png(f,width=w,height=h,units="in",res=300,type="cairo");print(p);dev.off()}
dev_expr_file<-file.path(root,"results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
dev_meta_file<-file.path(root,"results/gate4/emtab7264_G2_G3_development_sample_map.tsv")
ext_expr_file<-file.path(root,"results/gate17/gate17_external_full_gene_log2cpm.tsv.gz")
ext_meta_file<-file.path(root,"results/gate6/gate6_external_evaluated_predictions.tsv")
core_file<-file.path(root,"results/gate18/gate18_sample_scores.tsv")
map_file<-file.path(root,"config/gate19_celltype_mapping.tsv");lock_file<-file.path(root,"config/gate19_tme_lock.tsv");pal_file<-file.path(root,"config/gate19_published_palette.tsv")
mcp_sig_file<-file.path(root,"vendor/gate19/MCPcounter-b6eac73e91c246fcff0bb1a5c68a816cd588fc48/Signatures/genes.txt")
source_archives<-file.path(root,c("vendor/gate19/MCPcounter_b6eac73.tar.gz","vendor/gate19/xCell_20e2919.tar.gz","vendor/gate19/EPIC_v1.1_0d3e942.tar.gz"))
inputs<-c(dev_expr_file,dev_meta_file,ext_expr_file,ext_meta_file,core_file,map_file,lock_file,pal_file,mcp_sig_file,source_archives);stopifnot(all(file.exists(inputs)))
read_mat<-function(p){x<-read.delim(gzfile(p),check.names=FALSE);rownames(x)<-x[[1]];m<-as.matrix(x[,-1,drop=FALSE]);storage.mode(m)<-"double";m}
dev<-read_mat(dev_expr_file);ext<-read_mat(ext_expr_file);dm<-read.delim(dev_meta_file,check.names=FALSE);em<-read.delim(ext_meta_file,check.names=FALSE)
dev<-dev[,dm$sample_id,drop=FALSE];ext<-ext[,em$sample_id,drop=FALSE]
mapping<-read.delim(map_file,check.names=FALSE);core<-read.delim(core_file,check.names=FALSE)
mcp_genes<-read.table(mcp_sig_file,sep="\t",header=TRUE,check.names=FALSE,stringsAsFactors=FALSE)

run_methods<-function(expr,cohort,rnaseq){
  message("MCPcounter ",cohort)
  mc<-MCPcounter.estimate(expr,featuresType="HUGO_symbols",genes=mcp_genes)
  message("xCell ",cohort)
  xc<-xCellAnalysis(expr,rnaseq=rnaseq,parallel.sz=1)
  message("EPIC ",cohort)
  lin<-if(rnaseq)pmax(2^expr-1,0) else 2^expr
  lin<-t(t(lin)/colSums(lin)*1e6)
  ep<-EPIC(bulk=lin,reference="TRef")
  list(MCPcounter=mc,xCell=xc,EPIC=t(ep$cellFractions),EPIC_gof=ep$fit.gof)
}
rd<-run_methods(dev,"E-MTAB-7264",FALSE);re<-run_methods(ext,"GSE299759",TRUE)
saveRDS(list(development=rd,external=re),file.path(res,"gate19_bulk_method_objects.rds"),compress=TRUE)

to_long<-function(obj,cohort){do.call(rbind,lapply(c("MCPcounter","xCell","EPIC"),function(method){m<-obj[[method]];data.frame(cohort=cohort,method=method,native_population=rep(rownames(m),each=ncol(m)),sample_id=rep(colnames(m),times=nrow(m)),score=as.vector(t(m))) }))}
all_scores<-rbind(to_long(rd,"E-MTAB-7264"),to_long(re,"GSE299759"))
write.table(all_scores,gzfile(file.path(res,"gate19_bulk_all_method_scores.tsv.gz")),sep="\t",quote=FALSE,row.names=FALSE)
mapped<-merge(all_scores,mapping,by=c("method","native_population"),all=FALSE)
stopifnot(nrow(mapped)==(56+47)*nrow(mapping))
write.table(mapped,gzfile(file.path(res,"gate19_bulk_mapped_scores.tsv.gz")),sep="\t",quote=FALSE,row.names=FALSE)

meta<-rbind(data.frame(sample_id=dm$sample_id,cohort="E-MTAB-7264",grade=dm$grade_binary,center=dm$center),data.frame(sample_id=em$sample_id,cohort="GSE299759",grade=em$grade_canonical,center=NA_character_))
meta$core12_score<-core$core12_score[match(paste(meta$cohort,meta$sample_id),paste(core$cohort,core$sample_id))]
mapped<-merge(mapped,meta,by=c("cohort","sample_id"),all.x=TRUE);stopifnot(!anyNA(mapped$grade),!anyNA(mapped$core12_score))
fit_one<-function(x,question){
 if(sd(x$score)==0)return(data.frame(beta=NA,se=NA,t=NA,p=NA,ci_low=NA,ci_high=NA,status="NOT_EVALUABLE_CONSTANT"))
 y<-as.numeric(scale(x$score));grade<-factor(x$grade,levels=c("G2","G3"));cs<-as.numeric(scale(x$core12_score));adjusted<-x$cohort[1]=="E-MTAB-7264"
 f<-if(question=="grade"){if(adjusted)lm(y~factor(x$center)+grade)else lm(y~grade)}else{if(adjusted)lm(y~factor(x$center)+cs)else lm(y~cs)}
 term<-if(question=="grade")"gradeG3" else "cs";co<-summary(f)$coefficients[term,];ci<-confint(f,term)
 data.frame(beta=co["Estimate"],se=co["Std. Error"],t=co["t value"],p=co["Pr(>|t|)"],ci_low=ci[1],ci_high=ci[2],status="EVALUABLE")
}
groups<-split(mapped,list(mapped$cohort,mapped$method,mapped$consensus_population),drop=TRUE)
assoc<-do.call(rbind,lapply(groups,function(x){do.call(rbind,lapply(c("grade","core12"),function(q){z<-fit_one(x,q);z$cohort<-x$cohort[1];z$method<-x$method[1];z$consensus_population<-x$consensus_population[1];z$native_population<-x$native_population[1];z$question<-q;z$n<-nrow(x);z}))}))
assoc$p_bh<-NA_real_
for(k in unique(paste(assoc$cohort,assoc$method,assoc$question))){i<-which(paste(assoc$cohort,assoc$method,assoc$question)==k);assoc$p_bh[i]<-p.adjust(ifelse(is.na(assoc$p[i]),1,assoc$p[i]),"BH")}
write.table(assoc,file.path(res,"gate19_bulk_association_results.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

consensus<-do.call(rbind,lapply(split(assoc,list(assoc$consensus_population,assoc$question),drop=TRUE),function(x){
 methods<-unique(x$method);rec<-lapply(methods,function(m){z<-x[x$method==m,];ok<-nrow(z)==2&&all(is.finite(z$beta));sgn<-if(ok&&all(z$beta>0))1 else if(ok&&all(z$beta<0))-1 else 0;data.frame(method=m,recurrent=sgn!=0,direction=sgn)})
 r<-do.call(rbind,rec);npos<-sum(r$direction==1);nneg<-sum(r$direction==-1);dir<-if(npos>=2)1 else if(nneg>=2)-1 else 0
 data.frame(consensus_population=x$consensus_population[1],question=x$question[1],positive_recurrent_methods=npos,negative_recurrent_methods=nneg,
            consensus_direction=dir,consensus_supported=dir!=0,n_method_cohort_fdr=sum(x$p_bh<.05,na.rm=TRUE),
            fdr_in_both_cohorts=all(vapply(unique(x$cohort),function(co)any(x$p_bh[x$cohort==co]<.05,na.rm=TRUE),logical(1))))
}))
write.table(consensus,file.path(res,"gate19_bulk_consensus_results.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Nicolle Fig.4c-d full locked boxplot grammar, no significance filtering.
box<-mapped;box$score_z<-ave(box$score,box$cohort,box$method,box$native_population,FUN=function(v)as.numeric(scale(v)))
box$grade<-factor(box$grade,levels=c("G2","G3"));box$panel<-paste(box$method,box$consensus_population,sep=" | ")
write.table(box,file.path(res,"gate19_bulk_boxplot_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p1<-ggplot(box,aes(grade,score_z,fill=grade))+geom_boxplot(width=.58,color="#000000",linewidth=.45,outlier.shape=NA)+
 geom_jitter(width=.12,shape=21,color="#000000",size=.7,stroke=.15,alpha=.65)+scale_fill_manual(values=c(G2="#1F78B4",G3="#E31A1C"),guide="none")+
 facet_grid(consensus_population~cohort+method,scales="free_y")+labs(x=NULL,y="Within-panel standardized abundance/enrichment")+
 theme_classic(base_size=6)+theme(strip.background=element_blank(),axis.text.x=element_text(size=5))
save_png(file.path(fig,"G19_F01_bulk_tme_grade_boxplots.png"),p1,15,14);ggsave(file.path(fig,"G19_F01_bulk_tme_grade_boxplots.pdf"),p1,width=15,height=14,device=cairo_pdf,bg="white")

# Nicolle Fig.4b heatmap grammar; asterisk denotes within-family BH<0.05.
h<-assoc[assoc$question=="grade",];h$row<-paste(h$consensus_population,h$method,sep=" | ");h$mark<-ifelse(h$p_bh<.05,"*","")
h$row<-factor(h$row,levels=rev(unique(h$row[order(h$consensus_population,h$method)])))
write.table(h,file.path(res,"gate19_bulk_consensus_heatmap_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p2<-ggplot(h,aes(cohort,row,fill=beta))+geom_tile(color="#FFFFFF",linewidth=.5)+geom_text(aes(label=mark),size=3)+
 scale_fill_gradient2(low="#1F78B4",mid="#FFFFFF",high="#E31A1C",midpoint=0,name="Std. beta")+
 labs(x=NULL,y=NULL)+theme_classic(base_size=8)+theme(axis.line=element_blank(),axis.ticks=element_blank())
save_png(file.path(fig,"G19_F02_bulk_tme_consensus_heatmap.png"),p2,6.4,8.2);ggsave(file.path(fig,"G19_F02_bulk_tme_consensus_heatmap.pdf"),p2,width=6.4,height=8.2,device=cairo_pdf,bg="white")

epic_qc<-rbind(data.frame(cohort="E-MTAB-7264",sample_id=rownames(rd$EPIC_gof),rd$EPIC_gof,check.names=FALSE),data.frame(cohort="GSE299759",sample_id=rownames(re$EPIC_gof),re$EPIC_gof,check.names=FALSE));write.table(epic_qc,file.path(res,"gate19_EPIC_fit_qc.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
summary<-data.frame(item=c("bulk_status","development_n","external_n","mapped_populations","association_tests","grade_consensus_supported","core12_consensus_supported"),value=c("COMPLETE_BULK_TME_CONSENSUS",56,47,length(unique(mapping$consensus_population)),nrow(assoc),sum(consensus$question=="grade"&consensus$consensus_supported),sum(consensus$question=="core12"&consensus$consensus_supported)))
write.table(summary,file.path(res,"gate19_bulk_gate_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
manifest<-data.frame(figure_id=rep(c("G19_F01","G19_F02"),each=2),file=c("G19_F01_bulk_tme_grade_boxplots.png","G19_F01_bulk_tme_grade_boxplots.pdf","G19_F02_bulk_tme_consensus_heatmap.png","G19_F02_bulk_tme_consensus_heatmap.pdf"),plot_type=rep(c("immune/stromal score boxplots","method-by-cohort effect heatmap"),each=2),published_source=rep(c("Nicolle et al. Nature Communications 2019 Fig.4c-d","Nicolle et al. Nature Communications 2019 Fig.4b"),each=2),palette_file="config/gate19_published_palette.tsv",source_table=rep(c("results/gate19/gate19_bulk_boxplot_source.tsv","results/gate19/gate19_bulk_consensus_heatmap_source.tsv"),each=2),status="GENERATED_BY_LOCKED_CONTRACT")
write.table(manifest,file.path(res,"gate19_bulk_figure_provenance_manifest.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
fp<-data.frame(file=inputs,bytes=file.info(inputs)$size,sha256=vapply(inputs,digest,character(1),algo="sha256",file=TRUE));write.table(fp,file.path(res,"gate19_bulk_input_fingerprints.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write_json(list(timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),R=R.version.string,packages=as.list(vapply(c("MCPcounter","xCell","EPIC","GSVA"),function(p)as.character(packageVersion(p)),character(1))),commits=list(MCPcounter="b6eac73e91c246fcff0bb1a5c68a816cd588fc48",xCell="20e2919eefd37e15af35f29f4944e30697098a28",EPIC="0d3e9421edbd85152b957829fb07bd96490e495b")),file.path(res,"gate19_bulk_environment.json"),pretty=TRUE,auto_unbox=TRUE)
cat("COMPLETE_BULK_TME_CONSENSUS\n")

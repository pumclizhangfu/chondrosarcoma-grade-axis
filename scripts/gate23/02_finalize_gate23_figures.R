#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(digest)
})
options(stringsAsFactors=FALSE)
root <- normalizePath(".",mustWork=TRUE)
res_dir <- file.path(root,"results/gate23")
fig_dir <- file.path(root,"figures/gate23")

# Re-render only the WGCNA panel to correct logarithmic-axis label clipping and
# keep threshold-line keys out of the biological-module legend. Data, geometry,
# thresholds, and published colors are unchanged from the locked contract.
x <- read.delim(file.path(res_dir,"gate23_G23_F03_source.tsv"),check.names=FALSE)
x$module_label <- ifelse(x$module=="P7_top30","P7 top30","Core12")
x$metric <- factor(x$metric,levels=c("Zsummary","medianRank"))
p <- ggplot(x,aes(module_size,value,color=module,shape=direction))+
  geom_hline(data=data.frame(metric=factor("Zsummary",levels=levels(x$metric)),y=2),
             aes(yintercept=y),color="#1F78B4",linetype=2,linewidth=.4,inherit.aes=FALSE)+
  geom_hline(data=data.frame(metric=factor("Zsummary",levels=levels(x$metric)),y=10),
             aes(yintercept=y),color="#E31A1C",linetype=2,linewidth=.4,inherit.aes=FALSE)+
  geom_point(size=3)+
  geom_text(aes(label=module_label),hjust=-.15,vjust=-.35,size=2.3,show.legend=FALSE)+
  facet_wrap(~metric,scales="free_y")+
  scale_x_log10(expand=expansion(mult=c(.10,.38)))+
  scale_color_manual(values=c(Core12="#1F78B4",P7_top30="#E31A1C"),
                     labels=c(Core12="Core12",P7_top30="P7 top30"),name="Module")+
  scale_shape_manual(values=c("E-MTAB-7264_to_GSE299759"=16,"GSE299759_to_E-MTAB-7264"=17),
                     labels=c("Development to external","External to development"),name="Direction")+
  labs(x="Module size",y=NULL,shape="Direction")+
  theme_classic(base_size=8)+theme(legend.position="right")
pdf_file <- file.path(fig_dir,"G23_F03_WGCNA_module_preservation.pdf")
ggsave(pdf_file,p,width=170/25.4,height=78/25.4,device=cairo_pdf,bg="white")

converter <- Sys.which("pdftoppm")
stopifnot(nzchar(converter))
old_wd <- getwd()
setwd(fig_dir)
pdfs <- list.files(".",pattern="^G23_F.*\\.pdf$",full.names=FALSE)
for (f in pdfs) {
  out <- sub("\\.pdf$","",f)
  status <- system2(converter,c("-png","-r","600","-singlefile",f,out))
  stopifnot(status==0L,file.exists(paste0(out,".png")))
}
setwd(old_wd)

files <- sort(list.files(fig_dir,pattern="^G23_F.*\\.(pdf|png)$",full.names=TRUE))
manifest <- data.frame(
  figure_id=sub("^(G23_F[0-9]{2}).*$","\\1",basename(files)),
  file=basename(files),bytes=file.info(files)$size,
  sha256=vapply(files,digest,character(1),algo="sha256",file=TRUE),
  contract="config/gate23_figure_contract.tsv",
  rendering_note=ifelse(grepl("G23_F03",basename(files)),
    "post-statistic label-clipping repair; data and locked geometry/palette unchanged",
    "original locked PDF; PNG rasterized from locked PDF at 600 dpi"),
  status="FINAL_PUBLISHED_CONTRACT_RENDER")
write.table(manifest,file.path(res_dir,"gate23_figure_provenance_manifest.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("FINAL_FIGURES_READY",nrow(manifest),"files\n")

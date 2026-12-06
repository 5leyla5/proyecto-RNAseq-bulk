# Bioinformatica II - R02b: diagnostico descriptivo, sin ajustar modelos.
# Ejecutar desde la raiz del repositorio con Rscript --vanilla.
options(stringsAsFactors=FALSE, warn=1)
cat('[R02b] Inicio\n')
f <- c(genes='docs/R_Rescate_TCGA/02_unidades/02_auditoria_genes_compartidos.csv', muestras='docs/R_Rescate_TCGA/02_unidades/01_auditoria_por_muestra.csv', marcadores='docs/E_Analisis_Bulk/14_cobertura_marcadores/01_auditoria_450_marcadores.csv')
stopifnot(all(file.exists(f)))
h <- unname(tools::md5sum(f))
g <- read.csv(f['genes']); m <- read.csv(f['marcadores']); a <- read.csv(f['muestras'])
stopifnot(nrow(g)==20288L,nrow(m)==450L,nrow(a)==50L,!anyDuplicated(g$gene_name),!anyDuplicated(m$gene),!anyDuplicated(a$file_id),sum(g$marker_NNLS450)==425L,sum(m$mapeado)==425L,length(unique(m$celltype_major))==9L,all(table(m$celltype_major)==50L))
i <- match(m$gene,g$gene_name)
stopifnot(identical(!is.na(i),m$mapeado),setequal(m$gene[m$mapeado],g$gene_name[g$marker_NNLS450]))
d <- cbind(m,g[i,c('gene_id','gene_type','n_reliable','log2_relative_length_proxy','MAD_log2_proxy','median_log2_TPM_CPM')]); rownames(d)<-NULL
d$proxy_fiable <- !is.na(d$n_reliable) & d$n_reliable>=40 & is.finite(d$log2_relative_length_proxy)
d$ratio_TPM_CPM <- 2^d$median_log2_TPM_CPM
med <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
quant <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
summarize <- function(x,grupo) {
 v <- x$median_log2_TPM_CPM; w <- x$log2_relative_length_proxy[x$proxy_fiable]; ok <- is.finite(v)
 data.frame(grupo=grupo,n_original=nrow(x),n_mapeados=sum(x$mapeado),n_pc=sum(x$gene_type=='protein_coding',na.rm=TRUE),n_delta=sum(ok),n_delta_positivo=sum(v[ok]>0),n_delta_negativo=sum(v[ok]<0),n_delta_cero=sum(v[ok]==0),mediana_log2=med(v),q25_log2=quant(v,.25),q75_log2=quant(v,.75),ratio_mediano=2^med(v),n_proxy_fiable=length(w),mediana_proxy_log2=med(w),mediana_MAD_proxy=med(x$MAD_log2_proxy[x$proxy_fiable]))
}
tipos <- sort(unique(d$celltype_major)); s <- do.call(rbind,lapply(tipos,function(t) summarize(d[d$celltype_major==t,],t)))
pc <- do.call(rbind,lapply(tipos,function(t) summarize(d[d$celltype_major==t & !is.na(d$gene_type) & d$gene_type=='protein_coding',],t)))
# Sensitivity: same delta, restricted to genes meeting R02 reliability criterion.
rob <- do.call(rbind,lapply(tipos,function(t) summarize(d[d$celltype_major==t & d$proxy_fiable,],t)))
# R02 delta medians use all positive observations, even in this restricted subset.
a$porcentaje_TPM_pc <- 100*a$sum_TPM_pc/a$sum_TPM
stopifnot(all(is.finite(a$porcentaje_TPM_pc)),all(a$porcentaje_TPM_pc>=0 & a$porcentaje_TPM_pc<=100+1e-5))
coverage <- a[order(a$porcentaje_TPM_pc),c('file_id','porcentaje_TPM_pc','TPM_retained_pct')]
stopifnot(identical(h,unname(tools::md5sum(f))))
out <- 'docs/R_Rescate_TCGA/02b_marcadores_unidades'; figs <- 'figures/R_Rescate_TCGA/02b_marcadores_unidades'
dir.create(out,recursive=TRUE,showWarnings=FALSE); dir.create(figs,recursive=TRUE,showWarnings=FALSE)
write.csv(d,file.path(out,'01_detalle_450_marcadores.csv'),row.names=FALSE)
write.csv(s,file.path(out,'02_resumen_por_tipo.csv'),row.names=FALSE)
write.csv(pc,file.path(out,'03_sensibilidad_protein_coding.csv'),row.names=FALSE)
write.csv(rob,file.path(out,'04_sensibilidad_genes_fiables.csv'),row.names=FALSE)
write.csv(coverage,file.path(out,'05_cobertura_muestras.csv'),row.names=FALSE)
write.csv(data.frame(archivo=unname(f),md5=h),file.path(out,'06_integridad.csv'),row.names=FALSE)
plot_delta <- function() {
 par(mar=c(5,13,3,1)); v <- lapply(rev(tipos),function(t) {x <- d$median_log2_TPM_CPM[d$celltype_major==t]; x[is.finite(x)]}); names(v)<-rev(tipos)
 boxplot(v,horizontal=TRUE,las=1,col='lightblue',main='Marcadores: cambio de CPM a TPM',xlab='Mediana por gen de log2(TPM/CPM)',outline=TRUE); abline(v=0,lty=2,col='grey35')
}
png(file.path(figs,'01_delta_por_tipo.png'),width=1600,height=1000,res=150); plot_delta(); dev.off()
pdf(file.path(figs,'01_delta_por_tipo.pdf'),width=10,height=6.5); plot_delta(); dev.off()
writeLines(c('# R02b - Efecto diferencial por tipo celular','Marcadores congelados B06, anotados por E14; union exacta por simbolo univoco.','Estadisticos descriptivos entre genes: no son replicas biologicas independientes. No se calculan p-valores.','Delta por gen: mediana de log2(TPM/CPM) en muestras positivas, con denominador de biblioteca original, calculada en R02.','Sensibilidad por protein-coding y por n_reliable >=40; este ultimo filtro restringe genes, no recalcula las medianas por muestra.','Proxy de longitud relativo: no corresponde a longitud fisica GENCODE independiente.','Los marcadores NNLS no representan todo el universo MuSiC; no permite inferir causalidad.','No se modifica la referencia, no se ajustan modelos ni se utilizan donantes TEST.'),file.path(out,'07_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(out,'08_sessionInfo.txt'))
print(s,row.names=FALSE); cat('\nProtein-coding:\n'); print(pc,row.names=FALSE); cat('\nGenes fiables:\n'); print(rob,row.names=FALSE); print(head(coverage,5),row.names=FALSE)
stopifnot(identical(h,unname(tools::md5sum(f))))
writeLines('OK: diagnostico descriptivo ejecutado',file.path(out,'R02b_OK.txt'))
cat('[R02b] COMPLETADO\n')

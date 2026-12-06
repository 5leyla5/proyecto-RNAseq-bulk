# E15d - Auditoria descriptiva del piloto, sin reajustar modelos.
options(stringsAsFactors=FALSE,warn=1)
cat('[E15d] Inicio\n'); flush.console()
suppressPackageStartupMessages({library(Matrix);library(SingleCellExperiment);library(ggplot2)})
base <- 'data/processed/TCGA_BRCA/15_piloto'
docs <- 'docs/E_Analisis_Bulk/15_piloto/03_auditoria'
local <- file.path(base,'03_auditoria')
figs <- 'figures/E_Analisis_Bulk/15_piloto/03_auditoria'
f <- c(pilot=file.path(base,'01_entradas_piloto_50.rds'),results=file.path(base,'03_resultados_piloto.rds'),ref='data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds',map='docs/E_Analisis_Bulk/13_armonizacion_genica/02_auditoria_genes_single_cell.csv',markers='docs/E_Analisis_Bulk/14_cobertura_marcadores/01_auditoria_450_marcadores.csv')
stopifnot(all(file.exists(f)),file.exists('docs/E_Analisis_Bulk/15_piloto/02_deconvolucion/E15c_OK.txt'))
ref <- readRDS(f['ref']); f <- c(f,sce=ref$MuSiC$sce_path)
stopifnot(all(file.exists(f)),identical(unname(tools::md5sum(f['sce'])),ref$MuSiC$md5))
h <- unname(tools::md5sum(f)); p <- readRDS(f['pilot']); r <- readRDS(f['results']); types <- ref$types; ids <- colnames(p$counts)
stopifnot(length(ids)==50L,length(types)==9L,identical(ids,p$metadata$file_id),identical(ids,p$auditoria$file_id),identical(dimnames(p$counts),dimnames(p$tpm)))
keys <- c('MuSiC_counts','MuSiC_tpm','NNLS425_counts','NNLS425_tpm')
stopifnot(setequal(names(r$P),keys))
for(k in keys) {z <- r$P[[k]]; stopifnot(identical(rownames(z),types),identical(colnames(z),ids),all(is.finite(z)),all(z>=0),all(abs(colSums(z)-1)<1e-6))}
for(d in c(docs,local,figs)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
marca <- file.path(docs,'E15d_OK.txt'); stopifnot(!file.exists(marca))
write <- function(x,n) write.csv(x,file.path(docs,n),row.names=FALSE)
flag <- as.logical(p$metadata$atipica_exploratoria); stopifnot(!anyNA(flag))
qc <- ifelse(flag,'Con_alertas','Sin_alertas'); eps <- 1e-8
cat('[E15d] Auditando ajuste ponderado y no ponderado\n')
fitrows <- list(); transitions <- list(); detail <- list()
for(u in c('counts','tpm')) {
 k <- paste0('MuSiC_',u); fit <- r$raw[[k]]; w <- r$P[[k]]; a <- fit$Est.prop.allgene
 stopifnot(setequal(rownames(a),ids),setequal(colnames(a),types))
 a <- t(as.matrix(a[ids,types,drop=FALSE])); stopifnot(all(is.finite(a)),all(a>=0),all(abs(colSums(a)-1)<1e-6))
 rs <- fit$r.squared.full; stopifnot(setequal(names(rs),ids)); rs <- rs[ids]
 tv <- 50*colSums(abs(w-a))
 fitrows[[u]] <- data.frame(unit=u,n=length(rs),n_finite=sum(is.finite(rs)),R2_min=min(rs[is.finite(rs)]),R2_median=median(rs[is.finite(rs)]),R2_max=max(rs[is.finite(rs)]),R2_negative=sum(rs<0,na.rm=TRUE),TV_weighted_unweighted_median=median(tv))
 transitions[[u]] <- do.call(rbind,lapply(types,function(t) data.frame(unit=u,celltype_major=t,zero_unweighted=sum(a[t,]<=eps),zero_weighted=sum(w[t,]<=eps),positive_to_zero=sum(a[t,]>eps&w[t,]<=eps),zero_to_positive=sum(a[t,]<=eps&w[t,]>eps),mean_unweighted_pct=100*mean(a[t,]),mean_weighted_pct=100*mean(w[t,]))))
 detail[[u]] <- data.frame(file_id=ids,unit=u,R2=as.numeric(rs),TV_weighted_unweighted=tv,QC=qc)
}
fits <- do.call(rbind,fitrows); trans <- do.call(rbind,transitions)
write(fits,'01_ajuste_MuSiC.csv');write(trans,'02_transiciones_cero.csv')
write.csv(do.call(rbind,detail),file.path(local,'01_ajuste_por_muestra.csv'),row.names=FALSE)
# Reproduce the cell-size component from all TRAIN genes/cells.
cat('[E15d] Auditando tamanos celulares TRAIN\n');flush.console()
sce <- readRDS(f['sce']); stopifnot(identical(as.integer(dim(sce)),c(29733L,56093L)),setequal(sce$Patient,ref$train),!any(sce$Patient%in%ref$test_reserved))
X <- assay(sce,'counts'); lib <- Matrix::colSums(X); stopifnot(sum(lib)==412051903)
ct <- as.character(sce$celltype_major); donor <- as.character(sce$Patient)
profiles <- aggregate(lib,list(Patient=donor,celltype_major=ct),mean); names(profiles)[3] <- 'UMI_por_celula'
sizes <- do.call(rbind,lapply(types,function(t){v<-profiles$UMI_por_celula[profiles$celltype_major==t];v<-v[v>0];data.frame(celltype_major=t,n_donantes=length(v),M_S=mean(v),mediana=median(v),min=min(v),max=max(v))}))
write(sizes,'03_tamanos_celulares_TRAIN.csv')
# Fixed diagnostic panel, no new signature selection.
panel <- data.frame(gene=c('CD3D','CD3E','TRAC','CD247','RGS5','MCAM','CSPG4','PDGFRB','ADIRF','CD79A','MS4A1','CD37'),target=c(rep('T-cells',4),rep('PVL',5),rep('B-cells',3)))
aud <- read.csv(f['map']); markers <- read.csv(f['markers'])
panel$estado_mapeo <- aud$estado[match(panel$gene,aud$gene_symbol)]
panel$en_firma_original <- panel$gene%in%markers$gene
panel$en_firma_425 <- panel$gene%in%markers$gene[as.logical(markers$mapeado)]
panel$detectados_counts <- panel$detectados_tpm <- panel$mediana_CPM <- panel$mediana_TPM <- NA_real_
rows <- list()
for(i in seq_len(nrow(panel))) {
 g<-panel$gene[i]
 if(g%in%rownames(p$counts)) {
 panel$detectados_counts[i]<-sum(p$counts[g,]>0);panel$detectados_tpm[i]<-sum(p$tpm[g,]>0)
 panel$mediana_CPM[i]<-median(1e6*p$counts[g,]/p$auditoria$total_counts);panel$mediana_TPM[i]<-median(p$tpm[g,])
 }
 if(g%in%rownames(X)) {
  for(t in types) {
   ii<-which(ct==t); v<-as.numeric(X[g,ii]); ll<-lib[ii]; dd<-donor[ii]
   # donor-level relative expression, averaged without weighting by cells
   rr<-tapply(v,dd,sum)/tapply(ll,dd,sum)
   rows[[length(rows)+1L]]<-data.frame(gene=g,celltype_major=t,n_donantes=length(rr),CPM_medio_donantes=1e6*mean(rr),deteccion_celular_pct=100*mean(v>0))
  }
 }
}
write(panel,'04_panel_biologico_bulk.csv'); scpanel<-do.call(rbind,rows);write(scpanel,'05_panel_biologico_TRAIN.csv')
rm(X,sce);invisible(gc())
# QC sensitivity, descriptive only, no hypothesis tests in pilot.
qrows<-list();qdetail<-list()
for(m in c('MuSiC','NNLS425')) {
 v<-50*colSums(abs(r$P[[paste0(m,'_tpm')]]-r$P[[paste0(m,'_counts')]]))
 qdetail[[m]]<-data.frame(file_id=ids,method=m,QC=qc,TV=v)
 for(g in unique(qc)) {z<-v[qc==g];qrows[[length(qrows)+1L]]<-data.frame(method=m,QC=g,n=length(z),min=min(z),median=median(z),mean=mean(z),max=max(z))}
}
qsum<-do.call(rbind,qrows);write(qsum,'06_sensibilidad_QC.csv')
write.csv(do.call(rbind,qdetail),file.path(local,'02_sensibilidad_QC_individual.csv'),row.names=FALSE)
# Figures
plot1<-ggplot(trans,aes(celltype_major,zero_weighted-zero_unweighted,fill=unit))+geom_col(position='dodge')+coord_flip()+theme_minimal()+labs(x=NULL,y='Cambio en numero de estimaciones <= 1e-8',fill='Unidad')
plot2<-ggplot(sizes,aes(reorder(celltype_major,M_S),M_S))+geom_col(fill='#347B91')+coord_flip()+theme_minimal()+labs(x=NULL,y='UMI por celula (media de donantes)')
plot3<-ggplot(scpanel,aes(celltype_major,gene,fill=log10(1+CPM_medio_donantes)))+geom_tile()+scale_fill_gradient(low='white',high='#347B91')+theme_minimal()+theme(axis.text.x=element_text(angle=50,hjust=1))+labs(x=NULL,y=NULL,fill='log10(1+CPM)')
for(ext in c('png','pdf')) for(nm in c('01_ceros','02_tamanos','03_panel_TRAIN')) {pl<-switch(nm,'01_ceros'=plot1,'02_tamanos'=plot2,'03_panel_TRAIN'=plot3);ggsave(file.path(figs,paste0(nm,'.',ext)),pl,width=10,height=6,dpi=300,bg='white')}
stopifnot(identical(h,unname(tools::md5sum(f))))
write(data.frame(path=unname(f),md5_antes=h,md5_despues=unname(tools::md5sum(f))),'07_integridad.csv')
writeLines(c('# E15d - Auditoria descriptiva','Sin reajuste de modelos ni cambio de firma.','Cero operacional: estimacion <= 1e-8, no ausencia biologica.','R2 mide ajuste de expresion, no exactitud celular.','Tamanos celulares reconstruidos como media de UMI por celula por donante, luego media entre donantes con poblacion presente. No son medidas absolutas de RNA.','Panel diagnostico fijo; NA indica no disponible, no cero.','CPM y TPM no son directamente equivalentes.','Comparacion QC descriptiva; no se excluyen muestras.','No se selecciona unidad por R2, concordancia o apariencia.'),file.path(docs,'08_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(docs,'09_sessionInfo.txt'))
print(fits,row.names=FALSE);print(trans,row.names=FALSE);print(sizes,row.names=FALSE);print(panel,row.names=FALSE);print(qsum,row.names=FALSE)
writeLines('OK',marca);cat('[E15d] COMPLETADO\n')

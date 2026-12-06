# Bioinformatica II - E15a: preparar piloto TCGA-BRCA en Windows
# Ejecutar desde la raiz del repositorio con Rscript --vanilla.
options(stringsAsFactors = FALSE, warn = 1)
inicio <- Sys.time()
cat('[E15a] Inicio\n'); flush.console()
for (p in c('Matrix','SingleCellExperiment','MuSiC')) {
  cat('Cargando:',p,'\n'); flush.console()
  suppressPackageStartupMessages(library(p, character.only=TRUE))
}
base <- 'data/processed/TCGA_BRCA'
docs <- 'docs/E_Analisis_Bulk/15_piloto/01_preparacion'
local <- file.path(base,'15_piloto')
f <- c(referencia='data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds',
 nnls=file.path(base,'14_cobertura_marcadores/02_referencia_NNLS425_TCGA.rds'),
 bulk=file.path(base,'13_armonizacion_genica/01_matriz_bulk_armonizada.rds'),
 metadata=file.path(base,'13_armonizacion_genica/02_metadata_bulk_armonizada.csv'),
 mapeo='docs/E_Analisis_Bulk/13_armonizacion_genica/01_mapeo_genes_compartidos.csv',
 piloto='docs/E_Analisis_Bulk/03_piloto/03_manifest_piloto_50_FINAL.txt',
 manifiesto='docs/E_Analisis_Bulk/06_cohorte_completa/manifest_1093_TCGA_BRCA.txt')
stopifnot(all(file.exists(f)),file.exists('docs/E_Analisis_Bulk/14_cobertura_marcadores/E14_OK.txt'))
marca <- file.path(docs,'E15a_OK.txt')
if(file.exists(marca)) stop('E15a ya completado')
ref <- readRDS(f['referencia']); nn <- readRDS(f['nnls'])
stopifnot(length(ref$train)==18L,length(ref$test_reserved)==8L,length(ref$types)==9L,
 length(ref$NNLS$genes)==450L,length(nn$genes_disponibles)==425L,qr(nn$A)$rank==9L,
 identical(nn$A,ref$NNLS$A[nn$genes_disponibles,,drop=FALSE]),
 file.exists(ref$MuSiC$sce_path),
 identical(unname(tools::md5sum(ref$MuSiC$sce_path)),ref$MuSiC$md5),
 identical(as.character(packageVersion('MuSiC')),ref$MuSiC$version),
 identical(packageDescription('MuSiC')$RemoteSha,ref$MuSiC$commit))
f <- c(f,sce=ref$MuSiC$sce_path)
hash_antes <- unname(tools::md5sum(f))
cat('[E15a] Cargando SCE TRAIN\n'); flush.console()
sce <- readRDS(ref$MuSiC$sce_path)
stopifnot(validObject(sce),identical(as.integer(dim(sce)),c(29733L,56093L)),
 setequal(sce$Patient,ref$train),!any(sce$Patient %in% ref$test_reserved),
 setequal(sce$celltype_major,ref$types),inherits(assay(sce,'counts'),'dgCMatrix'),
 sum(assay(sce,'counts'))==412051903,!anyDuplicated(rownames(sce)))
genes_sce <- rownames(sce); ncel <- ncol(sce); rm(sce); invisible(gc())
p <- read.delim(f['piloto'],quote='',check.names=FALSE)
m <- read.delim(f['manifiesto'],quote='',check.names=FALSE)
stopifnot(nrow(p)==50L,nrow(m)==1093L,!anyDuplicated(p$id),!anyDuplicated(m$id))
idx <- match(p$id,m$id)
if(anyNA(idx)) stop('Hay archivos del piloto E03 fuera de la cohorte E06: ',sum(is.na(idx)))
stopifnot(identical(p$filename,m$filename[idx]),identical(tolower(p$md5),tolower(m$md5[idx])),all(p$size==m$size[idx]))
rutas <- file.path('data/raw/TCGA_BRCA/expresion_completa',p$id,p$filename)
stopifnot(all(file.exists(rutas)),all(file.info(rutas)$size==p$size))
hash_raw <- unname(tools::md5sum(rutas))
stopifnot(identical(tolower(hash_raw),tolower(p$md5)))
cat('[E15a] 50 archivos MD5 OK\n')
bulk <- readRDS(f['bulk']); meta <- read.csv(f['metadata'],check.names=FALSE); map <- read.csv(f['mapeo'])
stopifnot(identical(dim(bulk),c(20288L,1093L)),identical(rownames(bulk),map$gene_symbol),
 identical(colnames(bulk),meta$file_id),all(p$id %in% colnames(bulk)),all(rownames(bulk) %in% genes_sce))
genes <- rownames(bulk); Y_counts <- bulk[,p$id,drop=FALSE]; rm(bulk)
meta <- meta[match(p$id,meta$file_id),,drop=FALSE]
stopifnot(identical(colnames(Y_counts),meta$file_id),all(meta$biblioteca_completa>0),all(colSums(Y_counts)>0))
Y_tpm <- matrix(NA_real_,nrow=length(genes),ncol=50L,dimnames=list(genes,p$id))
a <- vector('list',50L)
tecnicos <- c('N_unmapped','N_multimapping','N_noFeature','N_ambiguous')
for(j in seq_len(50L)) {
 d <- read.delim(rutas[j],comment.char='#',quote='',check.names=FALSE)
 stopifnot(all(c('gene_id','gene_name','unstranded','tpm_unstranded') %in% names(d)),!anyDuplicated(d$gene_id),all(tecnicos %in% d$gene_id))
 z <- d[!d$gene_id %in% tecnicos,,drop=FALSE]
 stopifnot(nrow(z)==60660L,all(is.finite(z$unstranded)),all(z$unstranded>=0),all(z$unstranded==floor(z$unstranded)),all(is.finite(z$tpm_unstranded)),all(z$tpm_unstranded>=0))
 ix <- match(map$gene_id_GDC,z$gene_id)
 stopifnot(!anyNA(ix),identical(z$gene_name[ix],genes),all(z$unstranded[ix]==Y_counts[,j]),sum(z$unstranded)==meta$biblioteca_completa[j])
 Y_tpm[,j] <- z$tpm_unstranded[ix]; tt <- sum(z$tpm_unstranded)
 stopifnot(abs(tt-1e6)<100)
 cr <- Y_counts[,j]/sum(z$unstranded); tr <- Y_tpm[,j]/tt
 a[[j]] <- data.frame(file_id=p$id[j],total_counts=sum(z$unstranded),counts_compartidos=sum(Y_counts[,j]),total_TPM=tt,TPM_compartidos=sum(Y_tpm[,j]),porcentaje_TPM_retenido=100*sum(Y_tpm[,j])/tt,genes_counts_positivos=sum(cr>0),genes_TPM_positivos=sum(tr>0),correlacion_spearman=cor(cr,tr,method='spearman'),correlacion_log_pearson=cor(log1p(cr*1e6),log1p(tr*1e6)))
 if(j%%10L==0L) cat('Archivos procesados:',j,'/50\n')
}
auditoria <- do.call(rbind,a)
stopifnot(identical(dimnames(Y_counts),dimnames(Y_tpm)),all(is.finite(Y_tpm)),all(Y_tpm>=0),all(colSums(Y_tpm)>0),all(is.finite(auditoria$correlacion_spearman)),all(is.finite(auditoria$correlacion_log_pearson)))
stopifnot(identical(hash_antes,unname(tools::md5sum(f))),identical(hash_raw,unname(tools::md5sum(rutas))))
dir.create(docs,recursive=TRUE,showWarnings=FALSE); dir.create(local,recursive=TRUE,showWarnings=FALSE)
archivo <- file.path(local,'01_entradas_piloto_50.rds')
obj <- list(counts=Y_counts,tpm=Y_tpm,metadata=meta,auditoria=auditoria,genes=genes,genes_NNLS=nn$genes_disponibles,manifiesto=p)
saveRDS(obj,archivo); stopifnot(identical(readRDS(archivo),obj))
resumen <- do.call(rbind,lapply(setdiff(names(auditoria),'file_id'),function(v){x<-auditoria[[v]];data.frame(indicador=v,minimo=min(x),mediana=median(x),media=mean(x),maximo=max(x))}))
write.csv(resumen,file.path(docs,'01_resumen_entradas_piloto.csv'),row.names=FALSE)
write.csv(data.frame(archivo=unname(f),md5_antes=hash_antes,md5_despues=unname(tools::md5sum(f))),file.path(docs,'02_integridad_fuentes.csv'),row.names=FALSE)
controles <- data.frame(indicador=c('Muestras_piloto','Genes_compartidos','Marcadores_NNLS_disponibles','Donantes_TRAIN','Celulas_TRAIN','Donantes_TEST_utilizados','Archivos_piloto_MD5_OK','Fuentes_modificadas'),valor=c(ncol(Y_counts),nrow(Y_counts),length(nn$genes_disponibles),length(ref$train),ncel,0L,length(rutas),0L))
write.csv(controles,file.path(docs,'03_controles_E15a.csv'),row.names=FALSE)
writeLines(c('# E15a - Preparacion del piloto','50 muestras E03 verificadas contra E06 y MD5.','STAR unstranded y tpm_unstranded: mismas muestras y genes.','Se conservan denominadores completos.','TPM exploratorio; no se asume equivalencia biologica con UMI.','Sin ajuste de modelos ni seleccion de marcadores.','Referencias congeladas intactas; matrices individuales fuera de Git.'),file.path(docs,'04_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(docs,'05_sessionInfo.txt'))
ns <- asNamespace('MuSiC')
for(nm in c('music_prop','music_basis','music.iter','music.basic')) if(exists(nm,envir=ns,inherits=FALSE)) writeLines(capture.output(print(get(nm,envir=ns))),file.path(docs,paste0('MuSiC_',nm,'.txt')))
print(controles,row.names=FALSE); print(resumen,row.names=FALSE)
cat('Tiempo en segundos:',as.numeric(difftime(Sys.time(),inicio,units='secs')),'\n')
writeLines('OK',marca); cat('[E15a] COMPLETADO\n')

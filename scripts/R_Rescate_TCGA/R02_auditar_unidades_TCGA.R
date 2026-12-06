# Bioinformatica II - Rescate metodologico R02 (solo diagnostico)
# Rscript --vanilla desde raiz del repositorio. Sin paquetes externos.
options(stringsAsFactors=FALSE, warn=1)
cat('[R02] Inicio\n'); flush.console()
out <- 'docs/R_Rescate_TCGA/02_unidades'
base <- 'data/processed/TCGA_BRCA'
f <- c(piloto=file.path(base,'15_piloto/01_entradas_piloto_50.rds'),
       mapeo='docs/E_Analisis_Bulk/13_armonizacion_genica/01_mapeo_genes_compartidos.csv',
       manifiesto='docs/E_Analisis_Bulk/06_cohorte_completa/manifest_1093_TCGA_BRCA.txt',
       referencia='data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds')
stopifnot(all(file.exists(f)))
obj <- readRDS(f['piloto']); p <- obj$manifiesto
m <- read.delim(f['manifiesto'],quote='',check.names=FALSE)
map <- read.csv(f['mapeo'],check.names=FALSE)
ref <- readRDS(f['referencia'])
stopifnot(nrow(p)==50L,nrow(m)==1093L,!anyDuplicated(p$id),!anyDuplicated(m$id),
 identical(colnames(obj$counts),p$id),identical(dimnames(obj$counts),dimnames(obj$tpm)),
 identical(rownames(obj$counts),map$gene_symbol),length(ref$NNLS$genes)==450L)
i <- match(p$id,m$id); stopifnot(!anyNA(i),identical(p$filename,m$filename[i]),identical(tolower(p$md5),tolower(m$md5[i])))
rutas <- file.path('data/raw/TCGA_BRCA/expresion_completa',p$id,p$filename)
stopifnot(all(file.exists(rutas)))
h0 <- unname(tools::md5sum(c(f,rutas))); stopifnot(identical(tolower(tail(h0,50)),tolower(p$md5)))
res <- vector('list',50); ratios <- matrix(NA_real_,60660,50); delta <- matrix(NA_real_,60660,50)
headers <- character(50); keys <- NULL
tecnicos <- c('N_unmapped','N_multimapping','N_noFeature','N_ambiguous')
for(j in seq_len(50)) {
 headers[j] <- readLines(rutas[j],n=1L)
 d <- read.delim(rutas[j],comment.char='#',quote='',check.names=FALSE)
 stopifnot(all(c('gene_id','gene_name','gene_type','unstranded','tpm_unstranded','fpkm_unstranded') %in% names(d)),all(tecnicos %in% d$gene_id))
 z <- d[!d$gene_id %in% tecnicos,,drop=FALSE]
 stopifnot(nrow(z)==60660L,!anyDuplicated(z$gene_id))
 if(j==1L) keys <- z[,c('gene_id','gene_name','gene_type')]
 stopifnot(identical(keys,z[,names(keys)]))
 ix <- match(map$gene_id_GDC,z$gene_id); stopifnot(!anyNA(ix),identical(z$gene_name[ix],map$gene_symbol))
 C <- z$unstranded; T <- z$tpm_unstranded; F <- z$fpkm_unstranded
 stopifnot(all(is.finite(c(C,T,F))),all(c(C,T,F)>=0),all(C==floor(C)),sum(F)>0,sum(C)>0,
 all(C[ix]==obj$counts[,j]),all(T[ix]==obj$tpm[,j]))
 pc <- z$gene_type=='protein_coding'; stopifnot(sum(F[pc])>0)
 # Compare two denominator hypotheses without choosing by visual fit.
 ta <- 1e6*F/sum(F); tp <- 1e6*F/sum(F[pc]);
 # Published values rounded to finite precision; inspect absolute errors.
 er <- abs(ta-T); ep <- abs(tp-T)
 ok <- C>0 & T>0; reliable <- C>=100 & T>=1
 # C/T = L_g * sample-specific constant under a fixed gene-length model.
 # Normalize by median of reliable protein-coding genes; NOT length in bases.
 anchor <- reliable & pc; stopifnot(sum(anchor)>100)
 q <- rep(NA_real_,length(C)); q[ok] <- C[ok]/T[ok]; q <- q/median(q[anchor])
 ratios[reliable,j] <- log2(q[reliable])
 delta[ok,j] <- log2(T[ok]/(1e6*C[ok]/sum(C)))
 res[[j]] <- data.frame(file_id=p$id[j],sum_counts=sum(C),sum_TPM=sum(T),sum_TPM_pc=sum(T[pc]),sum_FPKM=sum(F),sum_FPKM_pc=sum(F[pc]),
  max_abs_TPM_from_FPKM_all=max(er),mean_abs_all=mean(er),sum_abs_all=sum(er),
  max_abs_TPM_from_FPKM_pc=max(ep),mean_abs_pc=mean(ep),sum_abs_pc=sum(ep),
  zero_mask_counts_TPM=sum((C==0)!=(T==0)),zero_mask_counts_FPKM=sum((C==0)!=(F==0)),
  n_anchor=sum(anchor),n_genes_reliable=sum(reliable),TPM_retained_pct=100*sum(T[ix])/sum(T))
 if(j%%10==0) {cat('Archivos:',j,'/50\n'); flush.console()}
}
a <- do.call(rbind,res)
# Relative length proxy and stability, not independent validation of GDC lengths.
med <- function(x) if(all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
mad0 <- function(x) if(sum(is.finite(x))<2) NA_real_ else mad(x,constant=1,na.rm=TRUE)
keys$n_reliable <- rowSums(is.finite(ratios)); keys$log2_relative_length_proxy <- apply(ratios,1,med)
keys$MAD_log2_proxy <- apply(ratios,1,mad0); keys$median_log2_TPM_CPM <- apply(delta,1,med)
mi <- match(map$gene_id_GDC,keys$gene_id); stopifnot(!anyNA(mi))
g <- keys[mi,]; g$marker_NNLS450 <- g$gene_name %in% ref$NNLS$genes
# Use frozen marker annotations from B06/E14 if available, never infer type from bulk.
markers <- 'docs/E_Analisis_Bulk/14_cobertura_marcadores/01_auditoria_450_marcadores.csv'
# Report all mapped markers and compare with nonmarkers; no filtering or model fitting.
agg <- do.call(rbind,lapply(split(g,g$marker_NNLS450),function(x) data.frame(marker=x$marker_NNLS450[1],n=nrow(x),n_pc=sum(x$gene_type=='protein_coding'),n_proxy_40=sum(x$n_reliable>=40),median_log2_TPM_CPM=med(x$median_log2_TPM_CPM),median_MAD_proxy=med(x$MAD_log2_proxy[x$n_reliable>=40]))))
qc <- data.frame(indicador=c('muestras','genes_originales','genes_compartidos','marcadores_mapeados','MD5_raw_OK','fuentes_modificadas'),valor=c(nrow(a),nrow(keys),nrow(g),sum(g$marker_NNLS450),50,0))
stopifnot(identical(h0,unname(tools::md5sum(c(f,rutas)))),sum(g$marker_NNLS450)==425)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(a,file.path(out,'01_auditoria_por_muestra.csv'),row.names=FALSE)
write.csv(g,file.path(out,'02_auditoria_genes_compartidos.csv'),row.names=FALSE)
write.csv(agg,file.path(out,'03_resumen_marcadores.csv'),row.names=FALSE)
write.csv(data.frame(file_id=p$id,header=headers),file.path(out,'04_version_anotacion.csv'),row.names=FALSE)
write.csv(qc,file.path(out,'05_controles.csv'),row.names=FALSE)
write.csv(data.frame(archivo=c(unname(f),rutas),md5=h0),file.path(out,'06_integridad.csv'),row.names=FALSE)
writeLines(c('# R02 - Auditoria de unidades TCGA','50 muestras originales E15; sin exclusion ni ajuste.','Se evalua identidad algebraica TPM/FPKM con denominadores de todos los genes y protein-coding. No se presupone cual es correcto.','C/T normalizado por ancla: proxy de longitud relativa, no longitud GENCODE verificada. Consistencia entre muestras no prueba exactitud de la anotacion.','No se estima GC ni se reconstruye TPM desde GTF en esta fase.','Documentacion: https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/','No se utilizan donantes TEST ni se modifican referencias.'),file.path(out,'07_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(out,'08_sessionInfo.txt'))
cols <- c('sum_TPM','sum_TPM_pc','max_abs_TPM_from_FPKM_all','sum_abs_all','max_abs_TPM_from_FPKM_pc','sum_abs_pc','zero_mask_counts_TPM','zero_mask_counts_FPKM')
print(do.call(rbind,lapply(cols,function(k) data.frame(indicador=k,min=min(a[[k]]),median=median(a[[k]]),max=max(a[[k]])))),row.names=FALSE)
print(agg,row.names=FALSE); print(qc,row.names=FALSE); print(unique(headers))
cat('Proxy MAD log2 (genes fiables en >=40 muestras):\n'); print(summary(g$MAD_log2_proxy[g$n_reliable>=40]))
writeLines('OK: auditoria ejecutada; interpretacion pendiente',file.path(out,'R02_OK.txt'))
cat('[R02] COMPLETADO\n')

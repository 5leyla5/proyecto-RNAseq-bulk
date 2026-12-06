# E15b/c - Auditoria de unidades y piloto TCGA. Ejecutar desde raiz.
options(stringsAsFactors=FALSE,warn=1)
cat('[E15c] Inicio\n'); flush.console()
suppressPackageStartupMessages({library(Matrix);library(SingleCellExperiment);library(MuSiC);library(ggplot2)})
base <- 'data/processed/TCGA_BRCA'
docs <- 'docs/E_Analisis_Bulk/15_piloto/02_deconvolucion'
local <- file.path(base,'15_piloto')
figs <- 'figures/E_Analisis_Bulk/15_piloto'
f <- c(pilot=file.path(local,'01_entradas_piloto_50.rds'),ref='data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds',nn=file.path(base,'14_cobertura_marcadores/02_referencia_NNLS425_TCGA.rds'))
stopifnot(all(file.exists(f)),file.exists('docs/E_Analisis_Bulk/15_piloto/01_preparacion/E15a_OK.txt'))
ref <- readRDS(f['ref']); nn <- readRDS(f['nn']); p <- readRDS(f['pilot'])
f <- c(f,sce=ref$MuSiC$sce_path)
stopifnot(all(file.exists(f)),identical(unname(tools::md5sum(f['sce'])),ref$MuSiC$md5),identical(as.character(packageVersion('MuSiC')),ref$MuSiC$version),identical(packageDescription('MuSiC')$RemoteSha,ref$MuSiC$commit))
h <- unname(tools::md5sum(f)); types <- ref$types; ids <- colnames(p$counts)
stopifnot(identical(dim(p$counts),c(20288L,50L)),identical(dimnames(p$counts),dimnames(p$tpm)),identical(ids,p$metadata$file_id),identical(ids,p$auditoria$file_id),identical(nn$A,ref$NNLS$A[nn$genes_disponibles,,drop=FALSE]),identical(colnames(nn$A),types))
for(d in c(docs,local,figs)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
marca <- file.path(docs,'E15c_OK.txt'); stopifnot(!file.exists(marca))
savecsv <- function(x,n) write.csv(x,file.path(docs,n),row.names=FALSE)
sce <- readRDS(f['sce']); stopifnot(identical(dim(sce),c(29733L,56093L)),setequal(sce$Patient,ref$train),!any(sce$Patient %in% ref$test_reserved),sum(assay(sce,'counts'))==412051903,all(rownames(p$counts) %in% rownames(sce)))
# Verify relative.ab from the installed version; no assumption about scaling.
ra <- get('relative.ab',asNamespace('MuSiC'))
writeLines(capture.output(print(ra)),file.path(docs,'MuSiC_relative.ab.txt'))
probe <- matrix(c(1,3,2,6),2); stopifnot(isTRUE(all.equal(unname(ra(probe)),unname(sweep(probe,2,colSums(probe),'/')))))
# Coverage outlier audit, no exclusion.
a <- p$auditoria; a$alerta_QC <- as.logical(p$metadata$atipica_exploratoria)
a$preservacion <- p$metadata$preservacion
stopifnot(!anyNA(a$alerta_QC))
a <- a[order(a$porcentaje_TPM_retenido),]; write.csv(a,file.path(local,'02_auditoria_cobertura_piloto.csv'),row.names=FALSE)
cat('Menor cobertura TPM:\n'); print(a[1,c('porcentaje_TPM_retenido','alerta_QC','preservacion')],row.names=FALSE)
# Both inputs share exactly the same positive mask in this pilot? Report, not force.
cat('Diferencias en mascara de deteccion:',sum((p$counts>0)!=(p$tpm>0)),'\n')
validate <- function(P){stopifnot(identical(dim(P),c(9L,50L)),identical(rownames(P),types),identical(colnames(P),ids),all(is.finite(P)),all(P>=0),all(abs(colSums(P)-1)<1e-6)); P}
P <- list(); audits <- list(); raw <- list()
for(unit in c('counts','tpm')) {
 Y <- as.matrix(p[[unit]]); stopifnot(all(is.finite(Y)),all(Y>=0),all(colSums(Y)>0))
 cat('[E15c] MuSiC',unit,'SCE completo\n'); flush.console()
 t0 <- Sys.time(); fit <- do.call(MuSiC::music_prop,c(list(bulk.mtx=Y,sc.sce=sce),ref$MuSiC$params))
 est <- fit$Est.prop.weighted; stopifnot(setequal(rownames(est),ids),setequal(colnames(est),types))
 key <- paste('MuSiC',unit,sep='_'); P[[key]] <- validate(t(as.matrix(est[ids,types,drop=FALSE])))
 audits[[key]] <- data.frame(model=key,n=50,seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),genes_min=min(colSums(!is.na(fit$Weight.gene))),genes_max=max(colSums(!is.na(fit$Weight.gene))))
 raw[[key]] <- fit; rm(fit); invisible(gc())
 cat('[E15c] NNLS425',unit,'\n'); flush.console(); t0 <- Sys.time()
 D <- nn$A/10000; denom <- if(unit=='counts') p$auditoria$total_counts else p$auditoria$total_TPM
 B <- sweep(Y[rownames(D),,drop=FALSE],2,denom,'/'); Q <- matrix(NA_real_,9,50,dimnames=list(types,ids)); res <- numeric(50)
 for(j in seq_len(50)) {b <- B[,j]; z <- as.numeric(coef(nnls::nnls(D,b))); stopifnot(all(is.finite(z)),all(z>=0),sum(z)>0); g <- as.numeric(crossprod(D,D%*%z-b)); tol <- 1e-8*max(1,max(abs(crossprod(D,b)))); stopifnot(all(g>=-tol),all(abs(g[z>1e-10])<=tol)); Q[,j] <- z/sum(z); res[j] <- sqrt(sum((b-D%*%z)^2))}
 key <- paste('NNLS425',unit,sep='_'); P[[key]] <- validate(Q); raw[[key]] <- res
 audits[[key]] <- data.frame(model=key,n=50,seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),genes_min=425,genes_max=425)
}
# No accuracy metrics: true fractions unavailable.
pred <- do.call(rbind,lapply(names(P),function(k)data.frame(model=k,file_id=rep(ids,each=9),celltype_major=rep(types,50),prediction=as.vector(P[[k]]))))
summary <- do.call(rbind,lapply(names(P),function(k)do.call(rbind,lapply(types,function(ct){v<-P[[k]][ct,];data.frame(model=k,celltype_major=ct,median=median(v),mean=mean(v),min=min(v),max=max(v),zero=sum(v<=1e-8))}))))
delta <- do.call(rbind,lapply(c('MuSiC','NNLS425'),function(k){d<-P[[paste0(k,'_tpm')]]-P[[paste0(k,'_counts')]];data.frame(method=k,celltype_major=types,mean_delta_pp=100*rowMeans(d),median_abs_delta_pp=100*apply(abs(d),1,median),mean_abs_delta_pp=100*rowMeans(abs(d)))}))
tv <- do.call(rbind,lapply(c('MuSiC','NNLS425'),function(k){v<-50*colSums(abs(P[[paste0(k,'_tpm')]]-P[[paste0(k,'_counts')]]));data.frame(method=k,min=min(v),median=median(v),mean=mean(v),max=max(v))}))
stopifnot(nrow(pred)==1800L,identical(h,unname(tools::md5sum(f))))
saveRDS(list(P=P,raw=raw,pred=pred),file.path(local,'03_resultados_piloto.rds'))
savecsv(summary,'01_resumen_proporciones.csv');savecsv(delta,'02_sensibilidad_por_tipo.csv');savecsv(tv,'03_distancia_composicional.csv');savecsv(do.call(rbind,audits),'04_auditoria_modelos.csv')
savecsv(data.frame(archivo=unname(f),md5_antes=h,md5_despues=unname(tools::md5sum(f))),'05_integridad.csv')
pl <- ggplot(pred,aes(celltype_major,100*prediction,fill=model))+geom_boxplot(outlier.size=.5)+coord_flip()+theme_minimal()+labs(x=NULL,y='Proporcion estimada (%)',fill='Escenario')
pd <- ggplot(delta,aes(celltype_major,mean_abs_delta_pp,fill=method))+geom_col(position='dodge')+coord_flip()+theme_minimal()+labs(x=NULL,y='Diferencia absoluta media (pp)',fill='Metodo')
for(ext in c('png','pdf')) {ggsave(file.path(figs,paste0('01_proporciones.',ext)),pl,width=12,height=7,dpi=300,bg='white');ggsave(file.path(figs,paste0('02_sensibilidad_unidades.',ext)),pd,width=10,height=6,dpi=300,bg='white')}
writeLines(c('# E15b/c - Piloto','SCE TRAIN completo; seleccion interna de genes MuSiC.','Parametros B06 intactos. NNLS425 conserva ceros y denominadores completos.','TPM y counts son escenarios de sensibilidad; no hay verdad celular en TCGA.','No se selecciona escala por concordancia ni por ajuste.','music_prop no devuelve estado de convergencia individual. R2 no es exactitud celular.','No se excluyen muestras.'),file.path(docs,'06_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(docs,'07_sessionInfo.txt'))
print(do.call(rbind,audits),row.names=FALSE);print(summary,row.names=FALSE);print(delta,row.names=FALSE);print(tv,row.names=FALSE)
writeLines('OK',marca);cat('[E15c] COMPLETADO\n')

# B05f.4 - MuSiC LODO, exclusivamente TRAIN. Ejecutar desde raiz.
suppressPackageStartupMessages({library(Matrix); library(SingleCellExperiment); library(MuSiC)})
options(stringsAsFactors=FALSE)
b <- 'data/processed/GSE176078/B'
d <- 'docs/B_Referencia_Celular'
p <- file.path(b,'05f_MuSiC/04_LODO')
out <- file.path(d,'05f_MuSiC/04_LODO')
part <- file.path(d,'02_particion')
stopifnot(file.exists(file.path(d,'05f_MuSiC/02_referencia/B05f2_OK.txt')),
          file.exists(file.path(d,'05f_MuSiC/03_piloto/B05f3_OK.txt')),
          file.exists(file.path(d,'05c_validacion_LODO/B05c_OK.txt')))
stopifnot(as.character(packageVersion('MuSiC'))=='1.0.0',
          identical(packageDescription('MuSiC')$RemoteSha,'f21fe67f5670d5e9fca0ad7550abaae3423eb59c'))
dir.create(p,recursive=TRUE,showWarnings=FALSE); dir.create(out,recursive=TRUE,showWarnings=FALSE)
train <- sort(readLines(file.path(part,'07_donantes_train.txt')))
test <- readLines(file.path(part,'08_donantes_test.txt'))
stopifnot(length(train)==18L,length(test)==8L,!any(train %in% test))
sce <- readRDS(file.path(b,'05f_MuSiC/01_sce_train.rds'))
m <- readRDS(file.path(b,'05c_LODO/01_mezclas_LODO.rds'))
info <- m$info; types <- sort(unique(as.character(sce$celltype_major)))
stopifnot(validObject(sce),identical(as.integer(dim(sce)),c(29733L,56093L)),
          setequal(sce$Patient,train),!any(sce$Patient %in% test),length(types)==9L,
          nrow(info)==558L,setequal(info$Patient,train),all(table(info$Patient)==31L),
          !anyDuplicated(info$mix_id),setequal(info$mix_id,colnames(m$counts)),
          setequal(info$mix_id,colnames(m$truth)),setequal(types,rownames(m$truth)))
cols <- c('config_id','Patient','mix_id','celltype_major','scenario','truth','prediction')
key <- function(x) paste(x$mix_id,x$celltype_major,sep='__')
expected <- function(donor) {
  z <- info[info$Patient==donor,,drop=FALSE]; ids <- as.character(z$mix_id)
  data.frame(config_id='MuSiC',Patient=donor,mix_id=rep(ids,each=9L),
    celltype_major=rep(types,length(ids)),scenario=rep(z$scenario,each=9L),
    truth=as.vector(m$truth[types,ids,drop=FALSE]))
}
validate <- function(z,donor) {
  e <- expected(donor); stopifnot(all(cols %in% names(z)),nrow(z)==279L,!anyDuplicated(key(z)))
  j <- match(key(e),key(z)); stopifnot(!anyNA(j)); z <- z[j,cols,drop=FALSE]
  stopifnot(all(z$config_id=='MuSiC'),all(z$Patient==donor),all(z$scenario==e$scenario),
    all(is.finite(z$truth)),max(abs(z$truth-e$truth))<1e-10,
    all(is.finite(z$prediction)),all(z$prediction>= -1e-8),
    max(abs(tapply(z$prediction,z$mix_id,sum)-1))<1e-6)
  z
}
# Reuse validated pilot; its configuration and exclusion were checked in B05f3.
pilot <- readRDS(file.path(b,'05f_MuSiC/03_piloto/02_predicciones_piloto.rds'))
pilot <- validate(pilot[pilot$config_id=='MuSiC',],train[1])
pilotcfg <- read.csv(file.path(d,'05f_MuSiC/03_piloto/05_configuracion_piloto.csv'))
stopifnot(pilotcfg$donante_piloto==train[1],pilotcfg$n_donantes_ajuste==17L,pilotcfg$donantes_test_incluidos==0L)
write_atomic <- function(x,path) {
  tmp <- paste0(path,'.tmp'); saveRDS(x,tmp); stopifnot(file.rename(tmp,path))
}
runfold <- function(donor) {
  fit <- sce[,sce$Patient!=donor]; stopifnot(setequal(fit$Patient,setdiff(train,donor)),setequal(fit$celltype_major,types))
  e <- expected(donor); ids <- unique(e$mix_id)
  bulk <- as.matrix(m$counts[,ids,drop=FALSE]); genes <- intersect(rownames(fit),rownames(bulk))
  stopifnot(length(genes)>0,all(is.finite(bulk)),all(bulk>=0),all(bulk==floor(bulk)),all(colSums(bulk)>0))
  fit <- fit[genes,]; bulk <- bulk[genes,,drop=FALSE]
  stopifnot(identical(rownames(fit),rownames(bulk)))
  t0 <- Sys.time()
  r <- MuSiC::music_prop(bulk.mtx=bulk,sc.sce=fit,markers=NULL,clusters='celltype_major',samples='Patient',select.ct=types,cell_size=NULL,ct.cov=FALSE,verbose=TRUE,iter.max=1000,nu=1e-4,eps=0.01,centered=FALSE,normalize=FALSE)
  est <- r$Est.prop.weighted
  stopifnot(setequal(rownames(est),ids),setequal(colnames(est),types))
  e$prediction <- as.vector(t(est[ids,types,drop=FALSE]))
  list(pred=validate(e,donor),audit=data.frame(Patient=donor,n_fit=17L,n_cells=ncol(fit),n_genes_input=length(genes),n_mixes=31L,seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),source='computed'))
}
res <- vector('list',length(train)); names(res)<-train
for (i in seq_along(train)) {
  donor <- train[i]; f <- file.path(p,paste0('fold_',donor,'.rds'))
  cat('\nFold',i,'/18:',donor,'\n')
  if(file.exists(f)) {
    a <- readRDS(f); a$pred <- validate(a$pred,donor)
    stopifnot(a$audit$Patient==donor,a$audit$n_fit==17L,a$audit$n_mixes==31L)
    cat('Checkpoint validado\n')
  } else {
    if(i==1L) a <- list(pred=pilot,audit=data.frame(Patient=donor,n_fit=17L,n_cells=pilotcfg$n_celulas_ajuste,n_genes_input=pilotcfg$n_genes_compartidos,n_mixes=31L,seconds=60*pilotcfg$minutos_MuSiC,source='pilot')) else a <- runfold(donor)
    write_atomic(a,f)
  }
  res[[i]] <- a; rm(a); invisible(gc())
}
music <- do.call(rbind,lapply(res,`[[`,'pred')); audit <- do.call(rbind,lapply(res,`[[`,'audit'))
stopifnot(nrow(music)==558L*9L,!anyDuplicated(key(music)),nrow(audit)==18L)
prev <- readRDS(file.path(b,'05c_LODO/02_predicciones_LODO.rds'))
prev <- prev[prev$config_id %in% c('BASE','U50_S4_N50'),cols,drop=FALSE]
for (method in c('BASE','U50_S4_N50')) {
  z <- prev[prev$config_id==method,]; j <- match(key(music),key(z))
  stopifnot(nrow(z)==nrow(music),!anyDuplicated(key(z)),!anyNA(j),
    all(z$Patient[j]==music$Patient),all(z$scenario[j]==music$scenario),
    max(abs(z$truth[j]-music$truth))<1e-10,all(is.finite(z$prediction)),
    all(z$prediction>= -1e-8),max(abs(tapply(z$prediction,z$mix_id,sum)-1))<1e-6)
}
pr <- rbind(prev,music); rownames(pr)<-NULL
pr$error<-pr$prediction-pr$truth; pr$abs_error<-abs(pr$error); pr$sq_error<-pr$error^2
pr$evaluation<-ifelse(pr$scenario=='natural','natural','simulated')
stopifnot(nrow(pr)==3L*558L*9L)
metrics <- function(f) {z<-aggregate(f,pr,mean); z$MAE<-z$abs_error; z$RMSE<-sqrt(z$sq_error); z$bias<-z$error; z}
score <- metrics(cbind(abs_error,sq_error,error)~config_id+evaluation)
write.csv(score,file.path(out,'01_metricas_globales.csv'),row.names=FALSE)
write.csv(metrics(cbind(abs_error,sq_error,error)~config_id+evaluation+Patient),file.path(out,'02_metricas_por_donante.csv'),row.names=FALSE)
write.csv(metrics(cbind(abs_error,sq_error,error)~config_id+evaluation+celltype_major),file.path(out,'03_metricas_por_tipo.csv'),row.names=FALSE)
write.csv(metrics(cbind(abs_error,sq_error,error)~config_id+scenario),file.path(out,'04_metricas_por_escenario.csv'),row.names=FALSE)
write.csv(audit,file.path(out,'05_auditoria_folds.csv'),row.names=FALSE)
saveRDS(pr,file.path(p,'01_predicciones_comparadas.rds'))
writeLines(c('# B05f.4 - MuSiC LODO','18 donantes TRAIN, 31 mezclas por donante. Se excluye el donante de validacion antes de ajustar.','Se reutiliza el piloto CID3838 y las mezclas B05c. No se accede a expresion TEST.','MuSiC 1.0.0, commit f21fe67f5670d5e9fca0ad7550abaae3423eb59c; markers=NULL, cell_size=NULL, ct.cov=FALSE, iter.max=1000, nu=1e-4, eps=0.01, centered=FALSE, normalize=FALSE.','Criterio primario: MAE de las 540 mezclas simuladas, 30 por donante y nueve tipos. Naturales por separado.','RMSE calculado sobre todos los errores cuadrados del grupo. Sesgo global cercano a cero por composicionalidad; interpretar sesgo por tipo.','Resultados de validacion interna, no evaluacion final independiente.','Wang et al. 2019 https://doi.org/10.1038/s41467-018-08023-x'),file.path(out,'06_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'07_sessionInfo.txt'))
print(score,row.names=FALSE); print(audit,row.names=FALSE)
writeLines('OK',file.path(out,'B05f4_OK.txt')); cat('\n[B05f.4] COMPLETADO\n')

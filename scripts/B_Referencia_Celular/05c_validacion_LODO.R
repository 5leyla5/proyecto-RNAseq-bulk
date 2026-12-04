# B/05c: internal donor-level validation, GSE176078 TRAIN only.
# Run from repository root with Rscript --vanilla.
options(stringsAsFactors=FALSE)
inicio <- Sys.time()
for (p in c('BPCells','nnls','ggplot2')) if (!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
library(BPCells)
library(ggplot2)
source('scripts/B_Referencia_Celular/05_comun_firmas.R')
part <- 'docs/B_Referencia_Celular/02_particion'
b03 <- 'data/processed/GSE176078/B/03_train'
b04 <- 'data/processed/GSE176078/B/04_perfiles'
b05 <- 'docs/B_Referencia_Celular/05b_firmas_candidatas'
docs <- 'docs/B_Referencia_Celular/05c_validacion_LODO'
proc <- 'data/processed/GSE176078/B/05c_LODO'
figs <- 'figures/B_Referencia_Celular/05c_validacion_LODO'
stopifnot(file.exists(file.path(b05,'B05b_OK.txt')),file.exists(file.path(part,'B02_OK.txt')))
if(any(dir.exists(c(docs,proc,figs)))) stop('B05c output already exists; inspect before rerunning.')
train <- sort(readLines(file.path(part,'07_donantes_train.txt')))
test <- readLines(file.path(part,'08_donantes_test.txt'))
meta <- readRDS(file.path(b03,'metadata_train.rds'))
mat <- BPCells::open_matrix_dir(file.path(b03,'bpcells_counts_train'))
theta <- readRDS(file.path(b04,'02_expresion_relativa.rds'))
profiles <- readRDS(file.path(b04,'04_metadata_perfiles.rds'))
cfg <- read.csv(file.path(b05,'07_configuraciones_B05b.csv'))
global <- read.csv(file.path(b05,'01_diagnostico_51_firmas.csv'))
types <- sort(unique(meta$celltype_major))
stopifnot(length(train)==18L,length(test)==8L,!anyDuplicated(train),!anyDuplicated(test),length(intersect(train,test))==0L,
  setequal(unique(meta$Patient),train),setequal(unique(profiles$Patient),train),!any(meta$Patient %in% test),!any(profiles$Patient %in% test),
  identical(colnames(mat),rownames(meta)),identical(colnames(theta),profiles$profile_id),identical(rownames(mat),rownames(theta)),
  identical(dim(mat),c(29733L,56093L)),identical(dim(theta),c(29733L,133L)),length(types)==9L,
  !anyNA(meta$Patient),!anyNA(meta$celltype_major),all(table(meta$Patient)>=500),nrow(cfg)==51L,!anyDuplicated(cfg$config_id),setequal(cfg$config_id,global$config_id))
# A missing type is zero in mixture truth, not a zero reference profile.
counts_by_donor <- table(factor(meta$Patient,levels=train),factor(meta$celltype_major,levels=types))
prop_by_donor <- sweep(unclass(counts_by_donor),1,rowSums(counts_by_donor),'/')
rownames(prop_by_donor) <- train; colnames(prop_by_donor) <- types
seed <- 20261204L; n_mix <- 500L; reps <- 10L
RNGkind('Mersenne-Twister','Inversion','Rejection')
set.seed(seed)
# Generate and freeze all mixtures before fitting any candidate.
mixtures <- list(); membership <- list(); truth <- list(); mixinfo <- list()
for (d in train) {
  pool <- which(meta$Patient==d)
  labels <- meta$celltype_major[pool]
  freq <- table(labels)
  indices <- list(natural=pool)
  scenarios <- 'natural'
  for (scenario in c('uniform','balanced','variable')) for (r in seq_len(reps)) {
    w <- switch(scenario, uniform=rep(1,length(pool)), balanced=1/as.numeric(freq[labels]),
      variable={v <- setNames(rexp(length(freq)),names(freq)); as.numeric(v[labels])/as.numeric(freq[labels])})
    idx <- pool[sample.int(length(pool),n_mix,replace=FALSE,prob=w)]
    indices[[paste0(scenario,'_',r)]] <- idx
    scenarios <- c(scenarios,scenario)
  }
  for (i in seq_along(indices)) {
    idx <- indices[[i]]; id <- paste(d,names(indices)[i],sep='__')
    y <- as.numeric(rowSums(mat[,idx,drop=FALSE]))
    n <- as.integer(table(factor(meta$celltype_major[idx],levels=types)))
    stopifnot(all(meta$Patient[idx]==d),!anyDuplicated(idx),sum(n)==length(idx),sum(y)==sum(meta$library_size_UMI[idx]),sum(y)>0)
    mixtures[[id]] <- y
    membership[[id]] <- rownames(meta)[idx]
    truth[[id]] <- n/length(idx)
    mixinfo[[id]] <- data.frame(mix_id=id,Patient=d,subtype=unique(meta$subtype[pool]),scenario=scenarios[i],n_cells=length(idx),total_UMI=sum(y))
  }
  cat('Mixtures generated:',d,'\n')
}
Y <- do.call(cbind,mixtures); rownames(Y) <- rownames(mat)
P <- do.call(cbind,truth); rownames(P) <- types
info <- do.call(rbind,mixinfo); rownames(info) <- NULL
stopifnot(ncol(Y)==558L,ncol(P)==558L,identical(colnames(Y),info$mix_id),identical(colnames(P),info$mix_id),all(abs(colSums(P)-1)<1e-12))
rm(mixtures,truth,mat); gc()
# Check solver on a known solution before use.
stopifnot(max(abs(coef(nnls::nnls(diag(3),c(1,2,3)))-c(1,2,3)))<1e-10)
predictions <- list(); audit <- list(); fold_genes <- list()
record <- function(id,d,ix,pred) {
  stopifnot(identical(dim(pred),c(length(types),length(ix))),all(is.finite(pred)),all(pred>=0),all(abs(colSums(pred)-1)<1e-8))
  data.frame(config_id=id,Patient=d,mix_id=rep(info$mix_id[ix],each=length(types)),scenario=rep(info$scenario[ix],each=length(types)),
    celltype_major=rep(types,length(ix)),truth=as.vector(P[,ix,drop=FALSE]),prediction=as.vector(pred))
}
for (d in train) {
  fit <- setdiff(train,d); use <- profiles$Patient %in% fit; ix <- which(info$Patient==d)
  stopifnot(length(fit)==17L,!any(profiles$Patient[use] %in% c(d,test)),length(ix)==31L)
  base <- rowMeans(t(prop_by_donor[fit,,drop=FALSE]))
  predictions[[paste(d,'BASE',sep='__')]] <- record('BASE',d,ix,matrix(base,nrow=9,ncol=length(ix)))
  for (u in sort(unique(cfg$umbral))) {
    est <- tryCatch(calcular_estadisticas(theta[,use,drop=FALSE],profiles[use,,drop=FALSE],u,types),error=function(e)e)
    for (i in which(cfg$umbral==u)) {
      id <- cfg$config_id[i]; key <- paste(d,id,sep='__'); status <- 'OK'; ng <- NA_integer_; rank <- NA_integer_; min_markers <- NA_integer_
      if(inherits(est,'error')) {
        status <- paste('coverage_or_statistics:',conditionMessage(est))
      } else {
        f <- seleccionar_firma(est,cfg$estrategia[i],cfg$top_n[i],types)
        ng <- length(f$genes)
        if(cfg$estrategia[i]!='S5') min_markers <- min(f$por_tipo)
        A <- sweep(est$media[f$genes,,drop=FALSE],2,est$library_size[types],'*')
        diagA <- diagnosticar_matriz(A)
        rank <- if(is.null(diagA)) 0L else diagA$rango
        if(!f$completo) status <- 'incomplete_markers' else if(rank!=9L) status <- 'rank_deficient'
        if(status=='OK') {
          # Use raw summed counts divided by full library; never renormalize on selected genes.
          # A has relative expression * mean UMI/cell, from fitting donors only.
          # Common scalar scaling is numerically harmless; coefficients then normalized to sum 1.
          pred <- tryCatch(vapply(ix,function(j){
            b <- Y[f$genes,j]/info$total_UMI[j]
            fit_nnls <- nnls::nnls(A/10000,b)
            z <- as.numeric(coef(fit_nnls))
            if(any(!is.finite(z))||any(z<0)||sum(z)<=0) stop('Invalid NNLS coefficients')
            # Check first-order optimality rather than depending on version-specific mode text.
            D <- A/10000; grad <- as.numeric(crossprod(D,D%*%z-b))
            tol <- 1e-8*max(1,max(abs(crossprod(D,b))))
            if(any(grad < -tol)||any(abs(grad[z>1e-10])>tol)) stop('NNLS KKT check failed')
            z/sum(z)
          },numeric(9)),error=function(e)e)
          if(inherits(pred,'error')) status <- paste('solver:',conditionMessage(pred)) else {
            predictions[[key]] <- record(id,d,ix,pred)
            fold_genes[[key]] <- f$genes
          }
        }
      }
      audit[[key]] <- data.frame(Patient=d,config_id=id,umbral=u,status=status,n_genes=ng,rank=rank,min_markers=min_markers)
    }
  }
  cat('LODO fold finished:',d,'|',match(d,train),'/18\n')
  gc()
}
audit <- do.call(rbind,audit); rownames(audit)<-NULL
pr <- do.call(rbind,predictions); rownames(pr)<-NULL
stopifnot(nrow(audit)==18L*51L,!anyDuplicated(audit[,c('Patient','config_id')]),!any(pr$Patient %in% test),
  nrow(pr)==(sum(audit$status=='OK')+18L)*31L*9L,
  !anyDuplicated(pr[,c('config_id','mix_id','celltype_major')]))
pr$error <- pr$prediction-pr$truth; pr$abs_error<-abs(pr$error); pr$sq_error<-pr$error^2
pr$evaluation <- ifelse(pr$scenario=='natural','natural','simulated')
# Equal weighting: within each donor, equal mixtures and cell types. Across donors, equal donors.
by_donor <- aggregate(cbind(abs_error,sq_error,error)~config_id+Patient+evaluation,pr,mean)
score <- aggregate(cbind(abs_error,sq_error,error)~config_id+evaluation,by_donor,mean)
names(score)[names(score)=='abs_error']<-'MAE'; names(score)[names(score)=='error']<-'bias'
score$RMSE <- sqrt(score$sq_error); score$sq_error<-NULL
# Signed bias across all types is necessarily near zero; report type-specific biases separately.
by_type_donor <- aggregate(cbind(abs_error,sq_error,error)~config_id+Patient+evaluation+celltype_major,pr,mean)
by_type <- aggregate(cbind(abs_error,sq_error,error)~config_id+evaluation+celltype_major,by_type_donor,mean)
names(by_type)[names(by_type)=='abs_error']<-'MAE'; names(by_type)[names(by_type)=='error']<-'bias'; by_type$RMSE<-sqrt(by_type$sq_error); by_type$sq_error<-NULL
folds <- aggregate(I(status=='OK')~config_id,audit,sum); names(folds)[2]<-'n_folds_OK'
folds <- rbind(folds,data.frame(config_id='BASE',n_folds_OK=18L))
score <- merge(score,folds,by='config_id',all.x=TRUE)
score$full_train_factible <- global$factible[match(score$config_id,global$config_id)]
score$full_train_factible[score$config_id=='BASE'] <- TRUE
score$eligible <- score$n_folds_OK==18L & score$full_train_factible & score$config_id!='BASE'
score <- score[order(score$evaluation,score$MAE,score$config_id),]
ranking <- score[score$evaluation=='simulated' & score$eligible,,drop=FALSE]
base_mae <- score$MAE[score$config_id=='BASE' & score$evaluation=='simulated']
ranking$MAE_baseline <- rep(base_mae,nrow(ranking))
ranking$delta_MAE_vs_baseline <- ranking$MAE-base_mae
# No automatic winner: review per-type and donor results before freezing.
# Compare all successful folds, but only complete 18-fold configurations are eligible.
for(p in c(docs,proc,figs)) dir.create(p,recursive=TRUE)
write <- function(x,n) write.csv(x,file.path(docs,n),row.names=FALSE)
write(info,'01_inventario_mezclas.csv')
write(data.frame(mix_id=rep(info$mix_id,each=9),celltype_major=rep(types,nrow(info)),truth=as.vector(P)),'02_proporciones_reales.csv')
write(audit,'03_auditoria_918_configuraciones_fold.csv')
write(score,'04_metricas_globales.csv'); write(by_donor,'05_metricas_por_donante.csv'); write(by_type,'06_metricas_por_tipo.csv'); write(ranking,'07_ranking_elegibles.csv')
write(aggregate(cbind(abs_error,sq_error,error)~config_id+Patient+scenario,pr,mean),'08_metricas_por_escenario_donante.csv')
write(by_type_donor,'09_metricas_tipo_donante.csv')
saveRDS(list(counts=Y,truth=P,info=info,membership=membership,seed=seed),file.path(proc,'01_mezclas_LODO.rds'))
saveRDS(pr,file.path(proc,'02_predicciones_LODO.rds')); saveRDS(fold_genes,file.path(proc,'03_genes_por_fold.rds'))
writeLines(c('# B/05c - Validacion interna LODO','', '18 donantes TRAIN; 17 ajuste y 1 validacion por fold. TEST original no utilizado.',
  'Una mezcla natural y 30 simuladas de 500 celulas por donante; sin reemplazo dentro de mezcla, posible solapamiento entre mezclas.',
  'Uniforme: pesos iguales por celula. Balanced: pesos inversos a frecuencia del tipo. Variable: pesos exponenciales por tipo divididos por frecuencia.',
  'Balanced y variable son muestreos ponderados, no cuotas exactas. Verdad = composicion realizada. No se crean celulas sinteticas.',
  'NNLS en escala lineal; referencia relativa media por donante escalada por UMI promedio por tipo. Coeficientes normalizados a suma uno.',
  'Baseline: promedio de proporciones celulares por donante de ajuste, incluyendo todos los tipos y ceros de ausencia.',
  'Criterio primario: MAE sobre simuladas con igual peso por donante y tipo; natural se analiza por separado.',
  'RMSE: raiz del promedio de errores cuadrados. Sesgo global firmado es trivial por cierre composicional; interpretar sesgo por tipo.',
  'Se requiere factibilidad en los 18 folds y TRAIN completo para ranking principal. No se selecciona ganador automaticamente.',
  'La validacion interna estima desempeno para seleccionar parametros; no sustituye TEST. Mezclas correlacionadas dentro de donante.',
  'Los umbrales, 500 celulas y 10 replicas por escenario son decisiones experimentales, no optimos publicados.',
  'El escalado UMI aproxima contribucion celular, no contenido absoluto de ARN ni garantiza transporte a TCGA.',
  'Tran et al. 2023: https://doi.org/10.1038/s41467-023-41385-5',
  'Avila Cobos et al. 2020: https://doi.org/10.1038/s41467-020-19015-1',
  'Wang et al. 2019: https://doi.org/10.1038/s41467-018-08023-x',
  'NNLS: https://CRAN.R-project.org/package=nnls'),file.path(docs,'10_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(docs,'11_sessionInfo.txt'))
write(data.frame(seed=seed,n_cells_simulated=n_mix,reps_per_scenario=reps,n_donors=18,n_mixes=nrow(info),n_configs=51,nnls_version=as.character(packageVersion('nnls'))),'12_configuracion.csv')
if(nrow(ranking)>0){
  top <- head(ranking,15); top$config_id <- factor(top$config_id,levels=rev(top$config_id))
  theme_b <- theme_minimal(base_size=12)+theme(plot.title=element_text(face='bold'),legend.position='top',plot.margin=margin(15,25,15,15))
  p1 <- ggplot(top,aes(MAE,config_id))+geom_col(fill='#3182BD')+geom_vline(xintercept=base_mae,linetype=2,colour='#C44E52')+labs(title='Validacion interna LODO: MAE',subtitle='15 mejores configuraciones completas; linea discontinua: basal',x='MAE (fraccion celular)',y=NULL)+theme_b
  best <- as.character(top$config_id[1]); z <- by_type[by_type$config_id %in% c(best,'BASE') & by_type$evaluation=='simulated',]
  p2 <- ggplot(z,aes(MAE,celltype_major,fill=config_id))+geom_col(position='dodge')+labs(title='Error por tipo celular',subtitle='Mejor MAE interno provisional frente al basal',x='MAE (fraccion celular)',y=NULL,fill='Modelo')+theme_b
  z <- by_donor[by_donor$config_id %in% c(best,'BASE') & by_donor$evaluation=='simulated',]
  p3 <- ggplot(z,aes(abs_error,Patient,colour=config_id))+geom_point(size=3)+labs(title='Error por donante de validacion',subtitle='Mejor MAE interno provisional frente al basal',x='MAE (fraccion celular)',y=NULL,colour='Modelo')+theme_b
  plots <- list('01_ranking_MAE'=p1,'02_MAE_por_tipo'=p2,'03_MAE_por_donante'=p3)
  for(n in names(plots)) for(ext in c('png','pdf')) ggsave(file.path(figs,paste0(n,'.',ext)),plots[[n]],width=11,height=8,dpi=300,bg='white')
}
cat('\n=== FOLD COVERAGE ===\n'); print(folds,row.names=FALSE)
cat('\n=== TOP ELIGIBLE ===\n'); print(head(ranking,15),row.names=FALSE)
cat('\n=== BASELINE ===\n'); print(score[score$config_id=='BASE',],row.names=FALSE)
cat('\n=== BEST PROVISIONAL BY TYPE ===\n'); if(nrow(ranking)>0) print(by_type[by_type$config_id %in% c(ranking$config_id[1],'BASE') & by_type$evaluation=='simulated',],row.names=FALSE)
cat('\nMinutes:',as.numeric(difftime(Sys.time(),inicio,units='mins')),'\n')
writeLines('OK',file.path(docs,'B05c_OK.txt'))
cat('[B05c] COMPLETED | Eligible configurations:',nrow(ranking),'\n')

# E16a: external exploratory concordance; run from project root.
options(stringsAsFactors=FALSE, warn=1, timeout=180)
cat('[E16a] Inicio\n')
if (!requireNamespace('jsonlite', quietly=TRUE)) stop('Falta jsonlite; no se instala automaticamente.')
base <- 'data/processed/TCGA_BRCA/15_piloto'
f <- c(pilot=file.path(base,'01_entradas_piloto_50.rds'), fit=file.path(base,'03_resultados_piloto.rds'), absolute='data/raw/TCGA_BRCA/validacion_externa/TCGA_mastercalls.abs_tables_JSedit.fixed.txt')
stopifnot(all(file.exists(f)))
h <- tools::md5sum(f)
out <- 'docs/E_Analisis_Bulk/16a_ABSOLUTE'; figs <- 'figures/E_Analisis_Bulk/16a_ABSOLUTE'
for(d in c(out,figs)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'E16a_OK.txt'))) stop('E16a ya completo; conservar resultados.')
writecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
p <- readRDS(f['pilot']); fit <- readRDS(f['fit']); ids <- p$metadata$file_id
stopifnot(length(ids)==50L,!anyDuplicated(ids),identical(ids,colnames(p$counts)),length(fit$P)==4L)
a <- read.delim(f['absolute'],check.names=FALSE,quote='',comment.char='',na.strings=c('NA',''))
stopifnot(all(c('array','sample','call status','purity') %in% names(a)))
a$purity <- suppressWarnings(as.numeric(a$purity)); a$sample <- toupper(trimws(a$sample)); a$array <- toupper(trimws(a$array))
a$vial <- substr(a$sample,1,16); a$case <- substr(a$sample,1,12)
a$eligible <- tolower(trimws(a[['call status']]))=='called' & is.finite(a$purity) & a$purity>=0 & a$purity<=1 & grepl('^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$',a$vial)
# Cache immutable API responses, independently per file. Never infer a barcode from UUID.
cache <- file.path(out,'gdc_json'); dir.create(cache,showWarnings=FALSE)
rows <- lapply(seq_along(ids),function(i){
 id <- ids[i]; stopifnot(grepl('^[0-9a-fA-F-]{36}$',id))
 dest <- file.path(cache,paste0(id,'.json'))
 url <- paste0('https://api.gdc.cancer.gov/files/',id,'?fields=file_id,associated_entities.entity_submitter_id,associated_entities.entity_type,cases.case_id,cases.submitter_id')
 if(!file.exists(dest)) {
   tmp <- tempfile(tmpdir=cache); download.file(url,tmp,mode='wb',quiet=TRUE,method='libcurl'); z <- jsonlite::fromJSON(tmp,simplifyVector=FALSE); stopifnot(identical(z$data$file_id,id)); stopifnot(file.rename(tmp,dest))
 }
 z <- jsonlite::fromJSON(dest,simplifyVector=FALSE)$data; stopifnot(identical(z$file_id,id))
 bc <- unique(unlist(lapply(z$associated_entities,function(e) e$entity_submitter_id),use.names=FALSE)); bc <- toupper(bc); bc <- bc[grepl('^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]($|-)',bc)]
 ca <- unique(unlist(lapply(z$cases,function(e)e$submitter_id),use.names=FALSE)); ca <- toupper(ca)
 cu <- unique(unlist(lapply(z$cases,function(e)e$case_id),use.names=FALSE))
 v <- unique(substr(bc,1,16)); status <- 'ok'
 if(length(v)!=1L || length(ca)!=1L || length(cu)!=1L) status <- 'GDC_ambiguo_o_sin_vial'
 if(status=='ok' && substr(v,1,12)!=ca) status <- 'GDC_case_inconsistente'
 if(status=='ok' && 'case_id' %in% names(p$metadata) && !identical(toupper(trimws(as.character(p$metadata$case_id[i]))),ca)) status <- 'case_id_local_no_coincide'
 if(i%%10==0) cat('GDC:',i,'/50\n')
 data.frame(file_id=id,case_barcode=if(length(ca)==1L)ca else NA_character_,vial=if(length(v)==1L)v else NA_character_,rna_entities=paste(bc,collapse=';'),gdc_case_id=if(length(cu)==1L)cu else NA_character_,mapping_status=status,url=url)
})
m <- do.call(rbind,rows)
m$purity <- NA_real_; m$absolute_sample <- NA_character_; m$n_absolute_candidates <- 0L; m$status <- m$mapping_status
for(i in seq_len(nrow(m))){
 if(m$mapping_status[i]!='ok') next
 ix <- which(!is.na(a$eligible) & a$eligible & a$vial==m$vial[i]); m$n_absolute_candidates[i] <- length(ix)
 if(length(ix)==1L){m$purity[i]<-a$purity[ix];m$absolute_sample[i]<-a$sample[ix];m$status[i]<-'matched_vial'} else m$status[i]<-if(length(ix)==0L)'sin_ABSOLUTE_called_mismo_vial' else 'ABSOLUTE_ambiguo'
}
# One independent observation per patient; exclude all ambiguous repeated cases.
dup <- !is.na(m$case_barcode) & (duplicated(m$case_barcode)|duplicated(m$case_barcode,fromLast=TRUE))
m$status[dup & m$status=='matched_vial'] <- 'paciente_repetido'
m$included <- m$status=='matched_vial'
m$alerta_QC <- p$metadata$atipica_exploratoria
writecsv(m,'01_cruce_50_muestras.csv'); print(table(m$status,useNA='ifany'))
models <- c('MuSiC_counts','MuSiC_tpm','NNLS425_counts','NNLS425_tpm'); stopifnot(setequal(names(fit$P),models))
long <- do.call(rbind,lapply(models,function(k){P<-fit$P[[k]];stopifnot(identical(colnames(P),ids),'Cancer Epithelial' %in% rownames(P),all(is.finite(P)),all(P>=0),all(abs(colSums(P)-1)<1e-6));data.frame(model=k,m,estimated=P['Cancer Epithelial',],row.names=NULL)}))
writecsv(long,'02_predicciones_y_pureza.csv')
set.seed(20261206)
metric <- function(d,k,subset_name){
 n <- nrow(d); x<-d$estimated;y<-d$purity
 valid <- n>=4L && length(unique(x))>1L && length(unique(y))>1L
 rho <- r <- NA_real_; lo<-hi<-NA_real_; nb<-0L
 if(valid){rho<-cor(x,y,method='spearman');r<-cor(x,y);b<-replicate(2000,{j<-sample.int(n,n,replace=TRUE);if(length(unique(x[j]))>1L && length(unique(y[j]))>1L)cor(x[j],y[j],method='spearman') else NA_real_});nb<-sum(is.finite(b));if(nb>=1000L){q<-quantile(b,c(.025,.975),na.rm=TRUE);lo<-q[1];hi<-q[2]}}
 data.frame(model=k,subset=subset_name,n=n,spearman=rho,IC95_low=lo,IC95_high=hi,bootstrap_valid=nb,pearson=r,median_prediction=if(n)median(x) else NA_real_,median_purity=if(n)median(y) else NA_real_)
}
res <- do.call(rbind,lapply(models,function(k){d<-long[long$model==k & long$included,];rbind(metric(d,k,'all_matched'),metric(d[!is.na(d$alerta_QC)& !as.logical(d$alerta_QC),],k,'sin_alertas_QC'))}))
writecsv(res,'03_correlaciones.csv'); print(res,row.names=FALSE)
plotall <- function(){op<-par(mfrow=c(2,2),mar=c(4.5,4.5,3,1));on.exit(par(op));for(k in models){d<-long[long$model==k & long$included,];s<-res[res$model==k & res$subset=='all_matched',];plot(d$purity,d$estimated,xlim=c(0,1),ylim=c(0,1),pch=19,col=ifelse(!is.na(d$alerta_QC)&as.logical(d$alerta_QC),'orange3','steelblue4'),xlab='ABSOLUTE purity',ylab='Cancer Epithelial estimada',main=sprintf('%s | n=%d | rho=%.2f',k,s$n,s$spearman));abline(0,1,lty=2,col='gray60')}}
png(file.path(figs,'01_pureza.png'),width=1800,height=1500,res=180);plotall();dev.off();pdf(file.path(figs,'01_pureza.pdf'),width=10,height=8);plotall();dev.off()
stopifnot(identical(h,tools::md5sum(f)))
writecsv(data.frame(file=unname(f),md5=unname(h)),'04_integridad.csv')
js <- list.files(cache,full.names=TRUE,pattern='\\.json$');writecsv(data.frame(file=js,md5=unname(tools::md5sum(js))),'05_integridad_GDC.csv')
writeLines(c('# E16a: contraste exploratorio ABSOLUTE','Fuente: https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5','Cruce por vial primario (16 caracteres), no por paciente solamente. RNA y DNA pueden proceder de porciones distintas. Sin fallback ni seleccion arbitraria de duplicados.','Solo ABSOLUTE called, purity finita entre 0 y 1. Una observacion por paciente; los repetidos se excluyen del contraste.','Cuatro escenarios E15 congelados; no se reejecutan ni se ajustan. Correlaciones descriptivas, IC bootstrap por paciente, 2000 replicas, semilla 20261206.','Sensibilidad sin alertas QC, no exclusion primaria. No hay umbral universal de aceptacion. No se selecciona un ganador confirmatorio.','ABSOLUTE no es verdad celular directa; correlacion no demuestra exactitud. No extrapolar a 1093 muestras.'),file.path(out,'06_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'07_sessionInfo.txt'))
writeLines(sprintf('OK computacional; n_matched=%d; interpretacion pendiente',sum(m$included)),file.path(out,'E16a_OK.txt'))
cat('[E16a] COMPLETADO\n')

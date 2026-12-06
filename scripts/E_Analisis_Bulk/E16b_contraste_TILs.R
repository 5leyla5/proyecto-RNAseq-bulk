# Run from project root. Exploratory external comparison, no model fitting.
options(stringsAsFactors=FALSE, warn=1)
cat('[E16b] Inicio\n')
if(!requireNamespace('readxl',quietly=TRUE)) stop('Falta readxl. Instalar explicitamente antes de ejecutar.')
base <- 'data/processed/TCGA_BRCA/15_piloto'
raw <- 'data/raw/TCGA_BRCA/validacion_externa'
f <- c(pilot=file.path(base,'01_entradas_piloto_50.rds'),fit=file.path(base,'03_resultados_piloto.rds'),mapping='docs/E_Analisis_Bulk/16a_ABSOLUTE/01_cruce_50_muestras.csv',xlsx=file.path(raw,'41467_2023_41385_MOESM10_ESM.xlsx'),description=file.path(raw,'41467_2023_41385_MOESM3_ESM.pdf'))
stopifnot(all(file.exists(f)))
h <- tools::md5sum(f)
out <- 'docs/E_Analisis_Bulk/16b_TILs'; figs <- 'figures/E_Analisis_Bulk/16b_TILs'
for(d in c(out,figs)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'E16b_OK.txt'))) stop('E16b ya completado.')
wc <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
p <- readRDS(f['pilot']); fit <- readRDS(f['fit']); ids <- p$metadata$file_id
stopifnot(length(ids)==50L,!anyDuplicated(ids),identical(ids,colnames(p$counts)))
m <- read.csv(f['mapping'],check.names=FALSE,na.strings=c('','NA'))
stopifnot(!anyDuplicated(m$file_id),setequal(m$file_id,ids))
m <- m[match(ids,m$file_id),,drop=FALSE]
stopifnot(identical(m$file_id,ids),identical(toupper(trimws(as.character(p$metadata$case_id))),m$case_barcode),all(m$mapping_status=='ok'),all(substr(m$vial,1,12)==m$case_barcode))
t <- as.data.frame(readxl::read_excel(f['xlsx'],sheet='Sheet1',skip=3,col_types=c('text','text','text','numeric','numeric')))
stopifnot(identical(names(t),c('sampleBarcode','sampleID','method','predicted lymphocyte population','Saltz et al-estimated TIL population')),nrow(t)==8028L)
t$sampleID <- toupper(trimws(t$sampleID)); t$sampleBarcode <- toupper(trimws(t$sampleBarcode)); t$til <- t[['Saltz et al-estimated TIL population']]
stopifnot(all(grepl('^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$',t$sampleID)),all(substr(t$sampleBarcode,1,16)==t$sampleID),all(is.finite(t$til)),all(t$til>=0 & t$til<=100),!anyDuplicated(t[c('sampleID','method')]),length(unique(t$sampleID))==892L,length(unique(t$method))==9L,all(table(t$sampleID)==9L))
# Repeated methods are not independent histology measurements.
u <- do.call(rbind,lapply(split(t,t$sampleID),function(d){stopifnot(length(unique(d$til))==1L,length(unique(d$sampleBarcode))==1L);data.frame(vial=d$sampleID[1],source_RNA_barcode=d$sampleBarcode[1],TIL_reported=d$til[1],n_methods=nrow(d))}))
wc(u,'01_TILs_fuente_sin_repeticiones.csv')
z <- m[,c('file_id','case_barcode','vial','rna_entities','mapping_status','alerta_QC')]
j <- match(z$vial,u$vial); z$TIL_reported <- u$TIL_reported[j]; z$source_RNA_barcode <- u$source_RNA_barcode[j]
z$status <- ifelse(is.na(j),'sin_TIL_mismo_vial','matched_vial')
z$exact_RNA_barcode <- vapply(seq_len(nrow(z)),function(i) if(is.na(j[i])) NA else z$source_RNA_barcode[i] %in% strsplit(z$rna_entities[i],';',fixed=TRUE)[[1]],logical(1))
dup <- duplicated(z$case_barcode)|duplicated(z$case_barcode,fromLast=TRUE)
z$status[dup & z$status=='matched_vial'] <- 'paciente_repetido'; z$included <- z$status=='matched_vial'
wc(z,'02_cruce_50_muestras.csv'); print(table(z$status)); print(table(z$exact_RNA_barcode,useNA='ifany'))
if(sum(z$included)<4L) stop('Menos de cuatro coincidencias: contraste no evaluable.')
models <- c('MuSiC_counts','MuSiC_tpm','NNLS425_counts','NNLS425_tpm'); stopifnot(setequal(names(fit$P),models))
long <- do.call(rbind,lapply(models,function(k){P<-fit$P[[k]];stopifnot(identical(colnames(P),ids),all(c('B-cells','T-cells') %in% rownames(P)),all(is.finite(P)),all(P>=0),all(abs(colSums(P)-1)<1e-6));data.frame(model=k,z,estimated_B=P['B-cells',],estimated_T=P['T-cells',],estimated=colSums(P[c('B-cells','T-cells'),,drop=FALSE]),row.names=NULL)}))
wc(long,'03_predicciones_y_TILs.csv')
set.seed(20261206)
metric <- function(d,k,s){n<-nrow(d);x<-d$estimated;y<-d$TIL_reported;rho<-r<-lo<-hi<-NA_real_;nb<-0L;status<-'no_evaluable';if(n>=4L && length(unique(x))>1L && length(unique(y))>1L){status<-'evaluado';rho<-cor(x,y,method='spearman');r<-cor(x,y);b<-replicate(2000,{i<-sample.int(n,n,replace=TRUE);if(length(unique(x[i]))>1L && length(unique(y[i]))>1L)cor(x[i],y[i],method='spearman') else NA_real_});nb<-sum(is.finite(b));if(nb>=1000L){q<-quantile(b,c(.025,.975),na.rm=TRUE);lo<-q[1];hi<-q[2]}};data.frame(model=k,subset=s,n=n,status=status,spearman=rho,IC95_low=lo,IC95_high=hi,bootstrap_valid=nb,pearson=r,n_zero=sum(x==0),median_prediction=if(n)median(x) else NA_real_,median_TIL_reported=if(n)median(y) else NA_real_)}
res<-do.call(rbind,lapply(models,function(k){d<-long[long$model==k & long$included,];rbind(metric(d,k,'all_matched'),metric(d[!is.na(d$alerta_QC)&!as.logical(d$alerta_QC),],k,'sin_alertas_QC'),metric(d[!is.na(d$exact_RNA_barcode)&d$exact_RNA_barcode,],k,'RNA_barcode_exacto'))}))
wc(res,'04_correlaciones.csv');print(res,row.names=FALSE)
plotall<-function(){op<-par(mfrow=c(2,2),mar=c(4.5,4.5,3,1));on.exit(par(op));for(k in models){d<-long[long$model==k & long$included,];s<-res[res$model==k & res$subset=='all_matched',];plot(d$TIL_reported,100*d$estimated,pch=19,col=ifelse(!is.na(d$alerta_QC)&as.logical(d$alerta_QC),'orange3','steelblue4'),xlab='Saltz TIL (escala publicada)',ylab='B + T estimado (%)',main=sprintf('%s | n=%d | rho=%.2f',k,s$n,s$spearman),ylim=c(0,100))}}
png(file.path(figs,'01_TILs.png'),width=1800,height=1500,res=180);plotall();dev.off();pdf(file.path(figs,'01_TILs.pdf'),width=10,height=8);plotall();dev.off()
stopifnot(identical(h,tools::md5sum(f)))
wc(data.frame(file=unname(f),md5=unname(h)),'05_integridad.csv')
writeLines(c('# E16b: contraste externo exploratorio TILs','Fuente: Supplementary Data 7, DOI 10.1038/s41467-023-41385-5; descripcion suplementaria archivada.','892 viales, nueve filas por vial. Se verifica igualdad de TIL y barcode y se conserva una observacion por vial. No se usan predicciones publicadas.','Cruce por vial primario, no por paciente; sensibilidad por barcode RNA exacto. Se excluyen pacientes repetidos. No se exige disponibilidad de ABSOLUTE.','Estimacion B-cells + T-cells. TIL en escala original publicada; no se interpreta como fraccion celular equivalente. No se calcula error absoluto entre magnitudes diferentes.','Spearman, Pearson, IC bootstrap por paciente (2000, semilla 20261206). Sensibilidad QC. Constantes no evaluables, no se fuerzan correlaciones.','Contraste exploratorio sobre piloto reutilizado; no seleccion confirmatoria ni ajuste de modelos. La histologia y RNA pueden proceder de distintas porciones.'),file.path(out,'06_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'07_sessionInfo.txt'))
if(!any(res$status[res$subset=='all_matched']=='evaluado')) stop('Ninguna correlacion principal evaluable.')
writeLines(sprintf('OK computacional; n_matched=%d; interpretacion pendiente',sum(z$included)),file.path(out,'E16b_OK.txt'))
cat('[E16b] COMPLETADO\n')

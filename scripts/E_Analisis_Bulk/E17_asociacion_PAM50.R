# E17: exploratory association, run from project root
options(stringsAsFactors=FALSE,warn=1)
cat('[E17] Inicio\n')
f <- c(clinical='data/raw/TCGA_BRCA/validacion_externa/BRCA_clinicalMatrix',pilot='data/processed/TCGA_BRCA/15_piloto/01_entradas_piloto_50.rds',fit='data/processed/TCGA_BRCA/15_piloto/03_resultados_piloto.rds',mapping='docs/E_Analisis_Bulk/16a_ABSOLUTE/01_cruce_50_muestras.csv')
if(any(!file.exists(f))) stop('Archivos faltantes: ',paste(f[!file.exists(f)],collapse='; '))
h <- tools::md5sum(f)
out <- 'docs/E_Analisis_Bulk/17_PAM50'; figs <- 'figures/E_Analisis_Bulk/17_PAM50'
for(d in c(out,figs)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'E17_OK.txt'))) stop('E17 ya completado; conservar resultados.')
wc <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
p <- readRDS(f['pilot']); fit <- readRDS(f['fit']); ids <- p$metadata$file_id
stopifnot(length(ids)==50L,!anyDuplicated(ids),identical(ids,colnames(p$counts)))
m <- read.csv(f['mapping'],check.names=FALSE,na.strings=c('','NA'))
stopifnot(!anyDuplicated(m$file_id),setequal(m$file_id,ids)); m <- m[match(ids,m$file_id),,drop=FALSE]
stopifnot(all(m$mapping_status=='ok'),identical(m$file_id,ids),identical(toupper(trimws(as.character(p$metadata$case_id))),m$case_barcode),all(substr(m$vial,1,12)==m$case_barcode),!anyDuplicated(m$case_barcode))
a <- read.delim(f['clinical'],check.names=FALSE,quote='',comment.char='',colClasses='character',na.strings=c('','NA','[Not Available]','[Not Applicable]','[Unknown]'),fill=FALSE)
stopifnot(all(c('sampleID','PAM50Call_RNAseq','sample_type','bcr_sample_barcode','age_at_initial_pathologic_diagnosis','pathologic_stage','histological_type') %in% names(a)),!anyDuplicated(a$sampleID),nrow(a)==1247L)
print(table(a$sample_type,a$PAM50Call_RNAseq,useNA='ifany'))
z <- m[,c('file_id','case_barcode','vial','alerta_QC')]; z$sampleID <- substr(z$vial,1,15); j <- match(z$sampleID,a$sampleID)
z$source_vial <- a$bcr_sample_barcode[j]; z$PAM50 <- a$PAM50Call_RNAseq[j]; z$sample_type <- a$sample_type[j]
z$age <- suppressWarnings(as.numeric(a$age_at_initial_pathologic_diagnosis[j])); z$stage <- a$pathologic_stage[j]; z$histology <- a$histological_type[j]
z$status <- 'matched_sample'; z$status[is.na(j)] <- 'sin_sampleID'; z$status[!is.na(j)&(is.na(z$sample_type)|z$sample_type!='Primary Tumor')] <- 'no_primario'
known <- !is.na(z$source_vial)&nzchar(z$source_vial); z$status[z$status=='matched_sample' & known & substr(z$source_vial,1,16)!=z$vial] <- 'vial_discordante'
z$vial_exact <- known & substr(z$source_vial,1,16)==z$vial
z$status[z$status=='matched_sample' & is.na(z$PAM50)] <- 'sin_PAM50'
lev <- c('LumA','LumB','Her2','Basal','Normal'); z$status[z$status=='matched_sample' & !z$PAM50 %in% lev] <- 'PAM50_no_reconocido'
z$included <- z$status=='matched_sample'; wc(z,'01_cruce_50_muestras.csv'); print(table(z$status)); print(table(z$PAM50[z$included],useNA='ifany')); print(table(z$vial_exact[z$included],useNA='ifany'))
models <- c('MuSiC_counts','MuSiC_tpm','NNLS425_counts','NNLS425_tpm'); stopifnot(setequal(names(fit$P),models))
long <- do.call(rbind,lapply(models,function(k){P <- fit$P[[k]];stopifnot(identical(colnames(P),ids),all(c('Cancer Epithelial','B-cells','T-cells') %in% rownames(P)),all(is.finite(P)),all(P>=0),all(abs(colSums(P)-1)<1e-6));rbind(data.frame(z,model=k,outcome='Cancer_Epithelial',value=as.numeric(P['Cancer Epithelial',])),data.frame(z,model=k,outcome='B_plus_T',value=as.numeric(colSums(P[c('B-cells','T-cells'),,drop=FALSE]))))}))
wc(long,'02_predicciones_PAM50.csv')
subsets <- list(all_matched=z$included,sin_alertas_QC=z$included & !is.na(z$alerta_QC) & !as.logical(z$alerta_QC),vial_exacto=z$included & z$vial_exact)
summary_rows <- list(); tests <- list(); conf <- list()
for(s in names(subsets)){
 zz <- z[subsets[[s]],,drop=FALSE]
 for(g in lev){d <- zz[zz$PAM50==g,,drop=FALSE]; conf[[length(conf)+1L]] <- data.frame(subset=s,PAM50=g,n=nrow(d),age_available=sum(is.finite(d$age)),age_median=if(any(is.finite(d$age)))median(d$age,na.rm=TRUE) else NA_real_,stage_available=sum(!is.na(d$stage)),histology_available=sum(!is.na(d$histology)),QC_alerts=sum(as.logical(d$alerta_QC),na.rm=TRUE))}
 for(k in models) for(o in c('Cancer_Epithelial','B_plus_T')){
 d <- long[long$model==k & long$outcome==o & long$file_id %in% zz$file_id,,drop=FALSE]; d$PAM50 <- factor(d$PAM50,levels=lev)
 for(g in lev){v <- d$value[d$PAM50==g]; q <- if(length(v))quantile(v,c(.25,.5,.75),names=FALSE) else rep(NA_real_,3);summary_rows[[length(summary_rows)+1L]] <- data.frame(subset=s,model=k,outcome=o,PAM50=g,n=length(v),median=q[2],q25=q[1],q75=q[3],n_zero=sum(v==0))}
 # Normal-like reported descriptively; four main subtypes tested only with >=5 each.
 dd <- d[d$PAM50 %in% lev[1:4],,drop=FALSE]; dd$PAM50 <- droplevels(dd$PAM50); tab <- table(factor(dd$PAM50,levels=lev[1:4])); ok <- all(tab>=5L) && length(unique(dd$value))>1L
 kw <- if(ok) kruskal.test(value~PAM50,data=dd) else NULL
 tests[[length(tests)+1L]] <- data.frame(subset=s,model=k,outcome=o,n=nrow(dd),min_group=min(tab),status=if(ok)'evaluado' else 'no_evaluable',H=if(ok)unname(kw$statistic) else NA_real_,p=if(ok)kw$p.value else NA_real_)
 }
}
su <- do.call(rbind,summary_rows); tt <- do.call(rbind,tests); cc <- do.call(rbind,conf)
# Adjust across all eight endpoint/model comparisons within each subset; sensitivity is descriptive.
tt$p_BH <- ave(tt$p,tt$subset,FUN=function(x)p.adjust(x,method='BH',n=8))
wc(su,'03_resumen_por_subtipo.csv');wc(tt,'04_pruebas_exploratorias.csv');wc(cc,'05_cobertura_covariables.csv')
print(su[su$subset=='all_matched' & ((su$model=='MuSiC_tpm' & su$outcome=='Cancer_Epithelial') | (su$model=='NNLS425_tpm' & su$outcome=='B_plus_T')),],row.names=FALSE);print(tt,row.names=FALSE)
plotall <- function(){op<-par(mfrow=c(1,2),mar=c(5,4,4,1));on.exit(par(op)); for(i in 1:2){k<-c('MuSiC_tpm','NNLS425_tpm')[i];o<-c('Cancer_Epithelial','B_plus_T')[i];d<-long[long$included & long$model==k & long$outcome==o,];if(!nrow(d)){plot.new();title('Sin datos');next};d$PAM50<-factor(d$PAM50,levels=lev);boxplot(100*value~PAM50,data=d,drop=FALSE,outline=FALSE,ylim=c(0,100),ylab='Fraccion estimada (%)',xlab='PAM50',main=paste(k,o,sep='\n'),col='grey90');stripchart(100*value~PAM50,data=d,vertical=TRUE,method='jitter',add=TRUE,pch=19,col='steelblue4',at=seq_along(lev))}}
set.seed(20261206);png(file.path(figs,'01_PAM50.png'),width=1800,height=900,res=150);plotall();dev.off();set.seed(20261206);pdf(file.path(figs,'01_PAM50.pdf'),width=12,height=6);plotall();dev.off()
stopifnot(identical(h,tools::md5sum(f)));wc(data.frame(file=unname(f),md5=unname(h)),'06_integridad.csv')
writeLines(c('# E17: asociacion exploratoria PAM50','Fuente: https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix','Se usa exclusivamente PAM50Call_RNAseq. Cruce por sampleID primario (15 caracteres), sin fallback por paciente. Vial discordante conocido excluido; vial desconocido permitido en principal y excluido en sensibilidad exacta.','Cancer Epithelial MuSiC TPM y B+T NNLS425 TPM priorizados retrospectivamente por E16; no confirmatorio. Cuatro configuraciones conservadas. No se mezclan composiciones.','Resumen descriptivo de cinco subtipos; Kruskal-Wallis exploratorio de cuatro subtipos principales solo si cada uno tiene >=5 pacientes y respuesta variable. Umbral operativo, no calculo de potencia. BH sobre ocho comparaciones por subconjunto. No se imputan datos faltantes.','Edad, estadio e histologia: cobertura descriptiva, no ajuste multivariable por n limitado. PAM50 deriva de expresion, no es validacion independiente; asociaciones no causales. No se modifican modelos.'),file.path(out,'07_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'08_sessionInfo.txt'))
if(!any(z$included))stop('Sin coincidencias PAM50 validas.')
writeLines(sprintf('OK computacional; n=%d; pruebas principales evaluables=%d',sum(z$included),sum(tt$subset=='all_matched'&tt$status=='evaluado')),file.path(out,'E17_OK.txt'));cat('[E17] COMPLETADO\n')

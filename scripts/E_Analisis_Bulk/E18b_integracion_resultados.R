# E18b: integracion de resultados existentes; no ajusta modelos.
options(stringsAsFactors=FALSE)
cat('[E18b] Inicio\n')
root <- 'docs/E_Analisis_Bulk'
f <- c(purity=file.path(root,'16a_ABSOLUTE/03_correlaciones.csv'), til=file.path(root,'16b_TILs/04_correlaciones.csv'), pam=file.path(root,'17_PAM50/03_resumen_por_subtipo.csv'), tests=file.path(root,'17_PAM50/04_pruebas_exploratorias.csv'), d='docs/C_Pseudobulk_Deconvolucion/06_predicciones_consolidadas/01_predicciones_TEST_consolidadas.csv')
if(any(!file.exists(f))) stop('Faltan: ',paste(f[!file.exists(f)],collapse='; '))
h <- tools::md5sum(f)
read <- function(k) read.csv(f[[k]],check.names=FALSE)
a <- read('purity'); b <- read('til'); p <- read('pam'); t <- read('tests'); d <- read('d')
models <- c('MuSiC_counts','MuSiC_tpm','NNLS425_counts','NNLS425_tpm')
get_main <- function(x){stopifnot(all(c('model','subset','n','spearman','IC95_low','IC95_high') %in% names(x))); x <- x[x$subset=='all_matched',];stopifnot(!anyDuplicated(x$model),setequal(x$model,models));x[match(models,x$model),]}
a <- get_main(a); b <- get_main(b)
stopifnot(all(a$n==48),all(b$n==42),all(is.finite(a$spearman)),all(is.finite(b$spearman)))
external <- data.frame(model=models,n_ABSOLUTE=a$n,rho_ABSOLUTE=a$spearman,low_ABSOLUTE=a$IC95_low,high_ABSOLUTE=a$IC95_high,n_TIL=b$n,rho_TIL=b$spearman,low_TIL=b$IC95_low,high_TIL=b$IC95_high)
p <- p[p$subset=='all_matched' & ((p$model=='MuSiC_tpm' & p$outcome=='Cancer_Epithelial') | (p$model=='NNLS425_tpm' & p$outcome=='B_plus_T')),]
stopifnot(nrow(p)==10,sum(p$n)==70,all(t$status=='no_evaluable'))
stopifnot(nrow(d)==6696, length(unique(d$Patient))==8, length(unique(d$mix_id))==248 || nrow(unique(d[c('Patient','mix_id')]))==248)
# Equal donor weighting; 30 simulated mixtures per donor, nine populations each.
s <- d[d$scenario!='natural',]; stopifnot(nrow(s)==6480)
s$ae <- abs(s$prediction-s$truth); s$se <- (s$prediction-s$truth)^2
q <- aggregate(cbind(ae,se)~config_id+Patient,s,mean)
stopifnot(all(table(q$config_id)==8))
q <- aggregate(cbind(ae,se)~config_id,q,mean)
metrics <- data.frame(model=q$config_id,MAE_pp=100*q$ae,RMSE_pp=100*sqrt(q$se))
out <- file.path(root,'18b_integracion'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
wc <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
wc(metrics,'01_metricas_TEST_simulado.csv');wc(external,'02_contraste_externo.csv');wc(p,'03_PAM50_descriptivo.csv')
wc(data.frame(file=unname(f),md5=unname(h)),'04_integridad.csv')
writeLines(c('# E18b: integracion de resultados','Se reutilizan predicciones congeladas y tablas existentes. No se entrenan modelos ni se modifican fuentes.','MAE y RMSE simulados: peso igual por donante, promedio de errores sobre mezclas y tipos; RMSE es raiz del MSE global.','ABSOLUTE y TIL son contrastes parciales, no verdad celular completa. Se presentan las cuatro configuraciones, sin combinar composiciones.','PAM50: analisis descriptivo; no se cumple el minimo operativo de cinco pacientes por subtipo principal.','La seleccion por componente en el piloto es retrospectiva y exploratoria; no demuestra superioridad estadistica.','Las auditorias R02-R03a son diagnosticos retrospectivos; no constituyen una nueva validacion independiente.'),file.path(out,'05_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'06_sessionInfo.txt'))
stopifnot(identical(h,tools::md5sum(f)))
print(metrics);print(external);print(p[,c('model','outcome','PAM50','n','median','q25','q75')]);cat('[E18b] COMPLETADO\n')

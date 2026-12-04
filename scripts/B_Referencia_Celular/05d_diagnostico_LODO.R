# B/05d - Diagnostico descriptivo de predicciones congeladas B05c.
# Ejecutar desde raiz del repositorio. No ajusta modelos ni lee TEST.
options(stringsAsFactors=FALSE)
library(ggplot2)
b <- 'docs/B_Referencia_Celular/05c_validacion_LODO'
p <- 'data/processed/GSE176078/B/05c_LODO'
d <- 'docs/B_Referencia_Celular/05d_diagnostico_LODO'
f <- 'figures/B_Referencia_Celular/05d_diagnostico_LODO'
part <- 'docs/B_Referencia_Celular/02_particion'
stopifnot(trimws(readLines(file.path(b,'B05c_OK.txt'))) == 'OK')
train <- readLines(file.path(part,'07_donantes_train.txt'))
test <- readLines(file.path(part,'08_donantes_test.txt'))
ranking <- read.csv(file.path(b,'07_ranking_elegibles.csv'))
best <- as.character(ranking$config_id[1])
stopifnot(best=='U50_S4_N50',length(train)==18L,length(test)==8L,!any(train %in% test))
x <- readRDS(file.path(p,'02_predicciones_LODO.rds'))
x <- x[x$config_id %in% c('BASE',best),]
stopifnot(nrow(x)==2L*558L*9L,setequal(x$Patient,train),!any(x$Patient %in% test),!anyDuplicated(x[,c('config_id','mix_id','celltype_major')]),all(is.finite(x$prediction)),all(is.finite(x$truth)),all(x$prediction>=0),all(x$truth>=0))
a <- x[x$config_id=='BASE',]; z <- x[x$config_id==best,]
key <- c('Patient','mix_id','scenario','evaluation','celltype_major')
q <- merge(a[,c(key,'truth','prediction')],z[,c(key,'truth','prediction')],by=key,suffixes=c('_base','_nnls'))
stopifnot(nrow(q)==558L*9L,all(q$truth_base==q$truth_nnls),all(abs(tapply(q$truth_base,q$mix_id,sum)-1)<1e-8),all(abs(tapply(q$prediction_nnls,q$mix_id,sum)-1)<1e-8),all(abs(tapply(q$prediction_base,q$mix_id,sum)-1)<1e-8))
q$truth <- q$truth_base
q$error_base <- q$prediction_base-q$truth
q$error_nnls <- q$prediction_nnls-q$truth
q$mae_base <- abs(q$error_base); q$mae_nnls <- abs(q$error_nnls)
q$sq_base <- q$error_base^2; q$sq_nnls <- q$error_nnls^2
q$delta <- q$mae_nnls-q$mae_base
metrics <- function(x,keys) aggregate(x[,c('mae_base','mae_nnls','sq_base','sq_nnls','error_base','error_nnls','delta')],x[,keys,drop=FALSE],mean)
finish_metrics <- function(x){ x$rmse_base <- sqrt(x$sq_base); x$rmse_nnls <- sqrt(x$sq_nnls); x }
# Equal weight to donor, then mixtures and types within each donor.
sc_d <- metrics(q,c('Patient','scenario'))
sc <- finish_metrics(metrics(sc_d,'scenario'))
sc_type <- finish_metrics(metrics(metrics(q,c('Patient','scenario','celltype_major')),c('scenario','celltype_major')))
sim <- q[q$evaluation=='simulated',]
donor <- finish_metrics(metrics(sim,'Patient'))
# Check aggregate result against B05c.
global <- read.csv(file.path(b,'04_metricas_globales.csv'))
stopifnot(abs(mean(donor$mae_nnls)-global$MAE[global$config_id==best & global$evaluation=='simulated'])<1e-10,abs(mean(donor$mae_base)-global$MAE[global$config_id=='BASE' & global$evaluation=='simulated'])<1e-10)
# Epithelial sum is a different estimand, not a new fitted model.
e <- q[q$celltype_major %in% c('Cancer Epithelial','Normal Epithelial'),]
ep <- aggregate(e[,c('truth','prediction_base','prediction_nnls')],e[,c('Patient','mix_id','scenario','evaluation')],sum)
ep$error_base <- ep$prediction_base-ep$truth; ep$error_nnls <- ep$prediction_nnls-ep$truth
ep$mae_base <- abs(ep$error_base); ep$mae_nnls <- abs(ep$error_nnls); ep$sq_base <- ep$error_base^2; ep$sq_nnls <- ep$error_nnls^2; ep$delta <- ep$mae_nnls-ep$mae_base
ep_metrics <- finish_metrics(metrics(metrics(ep,c('Patient','evaluation')),'evaluation'))
ca <- e[e$celltype_major=='Cancer Epithelial',c('Patient','mix_id','evaluation','error_nnls')]
no <- e[e$celltype_major=='Normal Epithelial',c('Patient','mix_id','evaluation','error_nnls')]
paired <- merge(ca,no,by=c('Patient','mix_id','evaluation'),suffixes=c('_cancer','_normal'))
paired$opposite <- paired$error_nnls_cancer*paired$error_nnls_normal<0
paired$cancer_under_normal_over <- paired$error_nnls_cancer<0 & paired$error_nnls_normal>0
paired_summary <- aggregate(cbind(opposite,cancer_under_normal_over)~evaluation,aggregate(cbind(opposite,cancer_under_normal_over)~Patient+evaluation,paired,mean),mean)
# False positive abundance in mixtures with no cells of that type.
absent <- sim[sim$truth==0,]
absent$n <- 1L
abs_d <- aggregate(cbind(prediction_base,prediction_nnls)~Patient+celltype_major,absent,mean)
abs_summary <- aggregate(cbind(prediction_base,prediction_nnls)~celltype_major,abs_d,mean)
abs_summary$n_donors <- as.integer(table(abs_d$celltype_major)[abs_summary$celltype_major])
abs_summary$n_mixtures <- as.integer(table(absent$celltype_major)[abs_summary$celltype_major])
# Donor-level alert audit; association is descriptive only.
alerts <- read.csv('docs/B_Referencia_Celular/05a_caracterizacion_genes/01_auditoria_perfiles.csv')
stopifnot(setequal(alerts$Patient,train),nrow(alerts)==133L)
alert_n <- aggregate(as.integer(alerts$alerta_IQR_log),list(Patient=alerts$Patient),sum)
names(alert_n)[2] <- 'n_alerts'
donor <- merge(donor,alert_n,by='Patient')
donor$alert_group <- ifelse(donor$n_alerts>0,'Con alertas','Sin alertas')
alert_summary <- finish_metrics(metrics(donor,'alert_group'))
alert_summary$n_donors <- as.integer(table(donor$alert_group)[alert_summary$alert_group])
# Export after validation. Preserve existing runs.
if(any(dir.exists(c(d,f)))) stop('Salida B05d existente: revisar antes de repetir.')
dir.create(d,recursive=TRUE);dir.create(f,recursive=TRUE)
w <- function(x,n) write.csv(x,file.path(d,n),row.names=FALSE)
w(sc,'01_metricas_escenario.csv');w(sc_type,'02_metricas_escenario_tipo.csv');w(donor,'03_diferencias_por_donante.csv');w(ep_metrics,'04_epiteliales_totales.csv');w(paired_summary,'05_errores_epiteliales_opuestos.csv');w(abs_summary,'06_predicciones_tipo_ausente.csv');w(alert_summary,'07_resumen_alertas.csv')
theme_b <- theme_minimal(base_size=12)+theme(legend.position='top',plot.title=element_text(face='bold'),plot.caption=element_text(hjust=0),plot.margin=margin(15,20,15,15))
long <- rbind(data.frame(scenario=sc$scenario,MAE=sc$mae_base,modelo='Basal'),data.frame(scenario=sc$scenario,MAE=sc$mae_nnls,modelo='NNLS'))
p1 <- ggplot(long,aes(MAE,scenario,fill=modelo))+geom_col(position='dodge')+labs(title='MAE por escenario',subtitle='LODO | 18 donantes TRAIN',x='MAE (fraccion celular)',y=NULL,fill=NULL)+theme_b
p2 <- ggplot(paired[paired$evaluation=='simulated',],aes(error_nnls_cancer,error_nnls_normal))+geom_hline(yintercept=0,colour='grey60')+geom_vline(xintercept=0,colour='grey60')+geom_point(alpha=.35,colour='#3182BD')+facet_wrap(~Patient)+labs(title='Errores epiteliales por donante',x='Error tumorales (estimado - real)',y='Error normales (estimado - real)',caption='Puntos: mezclas correlacionadas dentro de cada donante.')+theme_b
p3 <- ggplot(donor,aes(delta,reorder(Patient,delta),colour=alert_group))+geom_vline(xintercept=0,linetype=2)+geom_point(size=3)+labs(title='Diferencia de MAE frente al basal',subtitle='Valores positivos: NNLS empeora',x='MAE NNLS - MAE basal',y=NULL,colour=NULL,caption='Alertas IQR descriptivas; no implican causalidad.')+theme_b
plots <- list('01_MAE_escenario'=p1,'02_errores_epiteliales'=p2,'03_delta_donante'=p3)
for(n in names(plots)) for(ext in c('png','pdf')) ggsave(file.path(f,paste0(n,'.',ext)),plot=plots[[n]],width=11,height=8,dpi=300,bg='white')
writeLines(c('# B/05d - Diagnostico LODO','Se reutilizan predicciones congeladas B05c: BASE y U50_S4_N50.','No se ajustan modelos ni se utilizan datos TEST.','MAE y sesgo: igual peso por donante dentro de cada escenario.','Epiteliales totales: suma posterior de proporciones; estimando distinto, no nuevo ajuste.','Errores opuestos son compatibles con compensacion, no prueba de transferencia.','Tipos ausentes: media condicionada a ausencia, igual peso por donante con ausencia.','Alertas IQR: asociacion descriptiva, no causal. Mezclas dependientes dentro de donante.','Motivacion: Wang et al. 2019 https://doi.org/10.1038/s41467-018-08023-x','Tran et al. 2023 https://doi.org/10.1038/s41467-023-41385-5'),file.path(d,'08_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(d,'09_sessionInfo.txt'))
print(sc,row.names=FALSE);print(ep_metrics,row.names=FALSE);print(paired_summary,row.names=FALSE);print(abs_summary,row.names=FALSE);print(alert_summary,row.names=FALSE)
writeLines('OK',file.path(d,'B05d_OK.txt'))
cat('\n[B05d] COMPLETADO\n')

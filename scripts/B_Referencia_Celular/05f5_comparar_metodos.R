# B05f.5 - Comparacion descriptiva de predicciones LODO TRAIN existentes.
suppressPackageStartupMessages(library(ggplot2))
base <- 'docs/B_Referencia_Celular/05f_MuSiC'
input <- file.path(base,'04_LODO')
out <- file.path(base,'05_comparacion')
fig <- 'figures/B_Referencia_Celular/05f_MuSiC/05_comparacion'
stopifnot(file.exists(file.path(input,'B05f4_OK.txt')))
pr <- readRDS('data/processed/GSE176078/B/05f_MuSiC/04_LODO/01_predicciones_comparadas.rds')
methods <- c('BASE','U50_S4_N50','MuSiC')
stopifnot(nrow(pr)==3L*558L*9L,setequal(pr$config_id,methods),length(unique(pr$Patient))==18L,
          all(is.finite(pr$prediction)),all(is.finite(pr$truth)),
          !anyDuplicated(pr[c('config_id','mix_id','celltype_major')]))
stopifnot(all(table(pr$config_id,pr$Patient)==279L))
train <- readLines('docs/B_Referencia_Celular/02_particion/07_donantes_train.txt')
test <- readLines('docs/B_Referencia_Celular/02_particion/08_donantes_test.txt')
stopifnot(setequal(pr$Patient,train),!any(pr$Patient %in% test))
pr$error <- pr$prediction-pr$truth; pr$abs_error <- abs(pr$error); pr$sq_error <- pr$error^2
pr$evaluation <- ifelse(pr$scenario=='natural','natural','simulated')
pr$method <- factor(pr$config_id,levels=methods,labels=c('Basal','NNLS','MuSiC'))
s <- subset(pr,evaluation=='simulated'); stopifnot(nrow(s)==3L*540L*9L)
agg <- function(f,x) {a <- aggregate(f,x,mean); a$MAE <- a$abs_error; a$RMSE <- sqrt(a$sq_error); a$bias <- a$error; a}
g <- agg(cbind(abs_error,sq_error,error)~method+evaluation,pr)
old <- read.csv(file.path(input,'01_metricas_globales.csv'))
k <- paste(methods[match(g$method,c('Basal','NNLS','MuSiC'))],g$evaluation)
j <- match(k,paste(old$config_id,old$evaluation))
stopifnot(!anyNA(j),max(abs(g$MAE-old$MAE[j]))<1e-10,max(abs(g$RMSE-old$RMSE[j]))<1e-10)
a <- agg(cbind(abs_error,sq_error,error)~method+scenario,pr)
t <- agg(cbind(abs_error,sq_error,error)~method+celltype_major,s)
d <- agg(cbind(abs_error,sq_error,error)~method+Patient,s)
wide <- reshape(d[c('Patient','method','MAE')],idvar='Patient',timevar='method',direction='wide')
wide$delta_vs_basal <- wide$MAE.MuSiC-wide$MAE.Basal
wide$delta_vs_NNLS <- wide$MAE.MuSiC-wide$MAE.NNLS
summary_d <- data.frame(comparator=c('Basal','NNLS'),improved=c(sum(wide$delta_vs_basal<0),sum(wide$delta_vs_NNLS<0)),equal=c(sum(wide$delta_vs_basal==0),sum(wide$delta_vs_NNLS==0)),worse=c(sum(wide$delta_vs_basal>0),sum(wide$delta_vs_NNLS>0)),n_donors=18L)
dir.create(out,recursive=TRUE,showWarnings=FALSE); dir.create(fig,recursive=TRUE,showWarnings=FALSE)
cols <- c(Basal='#929BA8',NNLS='#E79451',MuSiC='#168B82')
style <- theme_minimal(base_size=12)+theme(legend.position='bottom',panel.grid.minor=element_blank(),plot.title=element_text(face='bold'))
saveplot <- function(p,n,w=10,h=6) {ggsave(file.path(fig,paste0(n,'.png')),p,width=w,height=h,dpi=300,bg='white'); ggsave(file.path(fig,paste0(n,'.pdf')),p,width=w,height=h,bg='white')}
long <- rbind(transform(g,metric='MAE',value=100*MAE),transform(g,metric='RMSE',value=100*RMSE))
long$evaluation <- factor(long$evaluation,levels=c('simulated','natural'),labels=c('Simuladas (540)','Naturales (18)'))
p <- ggplot(long,aes(method,value,fill=method))+geom_col(width=.7)+geom_text(aes(label=sprintf('%.2f',value)),vjust=-.4,size=3.5)+facet_grid(metric~evaluation)+scale_fill_manual(values=cols)+scale_y_continuous(expand=expansion(mult=c(0,.15)))+labs(title='Validacion interna: error global',x=NULL,y='Error (puntos porcentuales)',fill=NULL)+style
saveplot(p,'01_error_global')
a$scenario <- factor(a$scenario,levels=c('natural','uniform','variable','balanced'),labels=c('Natural','Uniforme','Variable','Equilibrada'))
p <- ggplot(a,aes(scenario,100*MAE,fill=method))+geom_col(position='dodge')+scale_fill_manual(values=cols)+labs(title='MAE por escenario',x=NULL,y='MAE (puntos porcentuales)',fill=NULL)+style
saveplot(p,'02_MAE_escenario')
p <- ggplot(t,aes(celltype_major,100*MAE,fill=method))+geom_col(position='dodge')+coord_flip()+scale_fill_manual(values=cols)+labs(title='MAE por tipo celular: mezclas simuladas',x=NULL,y='MAE (puntos porcentuales)',fill=NULL)+style
saveplot(p,'03_MAE_tipo',10,7)
p <- ggplot(d,aes(Patient,100*MAE,colour=method))+geom_point(position=position_dodge(width=.65),size=2.5)+coord_flip()+scale_colour_manual(values=cols)+labs(title='MAE por donante: mezclas simuladas',x=NULL,y='MAE (puntos porcentuales)',colour=NULL)+style
saveplot(p,'04_MAE_donante',10,8)
p <- ggplot(t,aes(celltype_major,100*bias,fill=method))+geom_hline(yintercept=0,colour='grey40')+geom_col(position='dodge')+coord_flip()+scale_fill_manual(values=cols)+labs(title='Sesgo por tipo celular: mezclas simuladas',x=NULL,y='Estimado menos observado (pp)',fill=NULL)+style
saveplot(p,'05_sesgo_tipo',10,7)
write.csv(wide,file.path(out,'01_comparacion_por_donante.csv'),row.names=FALSE)
write.csv(summary_d,file.path(out,'02_donantes_con_mejora.csv'),row.names=FALSE)
write.csv(t,file.path(out,'03_metricas_por_tipo_simuladas.csv'),row.names=FALSE)
writeLines(c('# B05f.5 - Comparacion interna','Se reutilizan predicciones B05f4; no se reajustan modelos.','Criterio primario: MAE de 540 mezclas simuladas TRAIN, con igual numero de mezclas por donante y nueve tipos.','Las 18 mezclas naturales se informan por separado.','Los errores se grafican en puntos porcentuales.','Sesgo global cercano a cero por restriccion de suma uno; interpretar sesgo por tipo.','Comparacion descriptiva; las mezclas de un donante no son replicas biologicas independientes.','No se accede a datos TEST. La evaluacion independiente queda pendiente.'),file.path(out,'04_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'05_sessionInfo.txt'))
print(g,row.names=FALSE); print(summary_d,row.names=FALSE); print(t[c('method','celltype_major','MAE','RMSE','bias')],row.names=FALSE)
writeLines('OK',file.path(out,'B05f5_OK.txt')); cat('\n[B05f.5] COMPLETADO\n')

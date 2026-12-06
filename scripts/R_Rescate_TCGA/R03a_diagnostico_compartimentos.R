# Run from project root with Rscript --vanilla. Descriptive reuse of TEST, no fitting.
options(stringsAsFactors=FALSE)
cat('[R03a] Inicio\n')
f <- c(pred='docs/C_Pseudobulk_Deconvolucion/06_predicciones_consolidadas/01_predicciones_TEST_consolidadas.csv', genes='docs/R_Rescate_TCGA/02_unidades/02_auditoria_genes_compartidos.csv', markers='docs/E_Analisis_Bulk/14_cobertura_marcadores/01_auditoria_450_marcadores.csv')
stopifnot(all(file.exists(f)))
md <- tools::md5sum(f)
p <- read.csv(f['pred'],check.names=FALSE)
g <- read.csv(f['genes'],check.names=FALSE)
m <- read.csv(f['markers'],check.names=FALSE)
map <- c('Cancer Epithelial'='Epithelial','Normal Epithelial'='Epithelial','CAFs'='Stromal','Endothelial'='Stromal','PVL'='Stromal','B-cells'='Lymphoid','T-cells'='Lymphoid','Plasmablasts'='Lymphoid','Myeloid'='Myeloid')
stopifnot(nrow(p)==6696, all(c('Patient','mix_id','scenario','celltype_major','truth','prediction','config_id') %in% names(p)),all(p$celltype_major %in% names(map)),all(is.finite(p$truth)),all(is.finite(p$prediction)),all(p$truth>=0),all(p$prediction>=0),length(unique(p$Patient))==8,length(unique(p$config_id))==3)
keys <- c('Patient','mix_id','scenario','config_id')
stopifnot(!anyDuplicated(p[c(keys,'celltype_major')]))
check <- aggregate(cbind(truth,prediction)~Patient+mix_id+scenario+config_id,p,sum)
stopifnot(nrow(check)==744,all(abs(check$truth-1)<1e-6),all(abs(check$prediction-1)<1e-6))
stopifnot(all(table(interaction(p$Patient,p$mix_id,p$scenario,p$config_id,drop=TRUE))==9))
p$compartment <- unname(map[p$celltype_major])
a <- aggregate(cbind(truth,prediction)~Patient+mix_id+scenario+config_id+compartment,p,sum)
a$abs_pp <- abs(a$prediction-a$truth)*100
a$sq_pp <- ((a$prediction-a$truth)*100)^2
a$bias_pp <- (a$prediction-a$truth)*100
# Donor-balanced summaries within each original scenario, no mixing natural and simulated.
b <- aggregate(cbind(abs_pp,sq_pp,bias_pp)~Patient+scenario+config_id+compartment,a,mean)
s <- aggregate(cbind(abs_pp,sq_pp,bias_pp)~scenario+config_id+compartment,b,mean)
s$RMSE_pp <- sqrt(s$sq_pp); s$sq_pp <- NULL; names(s)[names(s)=='abs_pp'] <- 'MAE_pp'
# Matched donor-level global compartment metrics within scenario.
d <- aggregate(cbind(abs_pp,sq_pp)~Patient+scenario+config_id,b,mean)
z <- aggregate(cbind(abs_pp,sq_pp)~scenario+config_id,d,mean)
z$RMSE_pp <- sqrt(z$sq_pp); z$sq_pp <- NULL; names(z)[names(z)=='abs_pp'] <- 'MAE_pp'
# Audit literal gene_type, distinguish IG/TR segments from protein_coding label.
stopifnot(!anyDuplicated(g$gene_name),!anyDuplicated(m$gene),nrow(m)==450)
j <- match(m$gene,g$gene_name); keep <- as.logical(m$mapeado)
stopifnot(sum(keep)==425,all(!is.na(j[keep])))
m$gene_type <- g$gene_type[j]; m$gene_type[!keep] <- NA
m$category <- ifelse(!keep,'No mapeado',ifelse(m$gene_type=='protein_coding','protein_coding',ifelse(grepl('^(IG|TR)_.*_gene$',m$gene_type),'IG_TR_gene','Otros')))
stopifnot(!anyNA(m$category))
t <- as.data.frame(table(celltype_major=m$celltype_major,gene_type=ifelse(keep,m$gene_type,'No mapeado'))); t <- t[t$Freq>0,]
u <- as.data.frame.matrix(table(m$celltype_major,m$category)); u <- data.frame(celltype_major=rownames(u),u,row.names=NULL,check.names=FALSE)
out <- 'docs/R_Rescate_TCGA/03a_diagnostico_compartimentos'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(identical(md,tools::md5sum(f)))
write.csv(a,file.path(out,'01_predicciones_agregadas.csv'),row.names=FALSE)
write.csv(s,file.path(out,'02_metricas_por_compartimento.csv'),row.names=FALSE)
write.csv(z,file.path(out,'03_metricas_globales_por_escenario.csv'),row.names=FALSE)
write.csv(t,file.path(out,'04_biotipos_marcadores.csv'),row.names=FALSE)
write.csv(u,file.path(out,'05_categorias_marcadores.csv'),row.names=FALSE)
write.csv(m,file.path(out,'06_detalle_biotipos.csv'),row.names=FALSE)
write.csv(data.frame(path=names(md),md5=unname(md)),file.path(out,'07_integridad.csv'),row.names=FALSE)
writeLines(c('Diagnostico retrospectivo de TEST ya evaluado; no validacion nueva ni seleccion de modelo.','Se suman predicciones y verdades existentes; no se ajusta una referencia de cuatro compartimentos.','MAE y RMSE en puntos porcentuales, igual peso por donante dentro de escenario; RMSE raiz del MSE agregado.','IG/TR se distinguen de la etiqueta literal protein_coding; categoria no implica funcionalidad comprobada.','No se modifican fuentes ni firmas.'),file.path(out,'08_metodologia.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'09_sessionInfo.txt'))
print(z,row.names=FALSE); print(s,row.names=FALSE); print(u,row.names=FALSE); print(t[t$celltype_major=='Plasmablasts',],row.names=FALSE)
writeLines('OK',file.path(out,'R03a_OK.txt')); cat('[R03a] COMPLETADO\n')

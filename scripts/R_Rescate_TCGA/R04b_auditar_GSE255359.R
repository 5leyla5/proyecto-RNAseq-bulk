# R04b: auditoria descriptiva; no deconvolucion ni ajuste.
options(stringsAsFactors=FALSE)
stopifnot(file.exists('README.md'))
base <- 'data/raw/GSE255359'
out <- 'docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
files <- c(counts=file.path(base,'GSE255359_RAW_RNAseq_counts.csv.gz'),soft=file.path(base,'GSE255359_family.soft.gz'),series=file.path(base,'GSE255359_series_matrix.txt.gz'),ref='data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds',map='docs/E_Analisis_Bulk/13_armonizacion_genica/01_mapeo_genes_compartidos.csv')
stopifnot(all(file.exists(files)))
md5 <- tools::md5sum(files)
write.csv(data.frame(role=names(files),path=unname(files),bytes=file.info(files)$size,md5=unname(md5)),file.path(out,'01_fuentes.csv'),row.names=FALSE)
readgz <- function(p) { z<-gzfile(p,'rt'); on.exit(close(z)); readLines(z,warn=FALSE) }
cat('[R04b] Inicio\n')
x <- read.csv(gzfile(files[['counts']]),check.names=FALSE,colClasses='character')
cat('Matriz original:',nrow(x),'filas;',ncol(x),'columnas\n')
cat('Primeros encabezados:\n'); print(head(names(x),20)); print(x[seq_len(min(3,nrow(x))),seq_len(min(7,ncol(x))),drop=FALSE])
soft <- readgz(files[['soft']]); series <- readgz(files[['series']])
# Conservar metadata literal, sin inferir tratamiento ni paciente.
starts <- grep('^\\^SAMPLE = ',soft)
ends <- c(starts[-1]-1L,length(soft))
meta <- do.call(rbind,lapply(seq_along(starts),function(i){
  s<-soft[starts[i]:ends[i]]; s<-s[grepl('^!Sample_',s)];
  data.frame(GSM=sub('^\\^SAMPLE = ','',soft[starts[i]]),key=sub(' = .*','',s),value=sub('^[^=]* = ','',s))
}))
if(is.null(meta)) stop('No se encontraron registros SAMPLE en SOFT')
write.csv(meta,file.path(out,'02_metadata_SOFT_literal.csv'),row.names=FALSE)
sm <- series[grepl('^!Sample_',series)]
writeLines(sm,file.path(out,'03_metadata_series_literal.txt'),useBytes=TRUE)
# Identificar columnas numericas y candidatos a identificador, sin eliminar filas.
isnum <- vapply(x,function(v){a<-suppressWarnings(as.numeric(v)); all(!is.na(a) | is.na(v) | v=='') && any(is.finite(a))},logical(1))
write.csv(data.frame(column=names(x),numeric_candidate=isnum,missing=vapply(x,function(v)sum(is.na(v)|v==''),integer(1)),unique_values=vapply(x,function(v)length(unique(v)),integer(1)),example=vapply(x,function(v)paste(head(v,3),collapse=' | '),character(1))),file.path(out,'04_columnas.csv'),row.names=FALSE)
ref<-readRDS(files[['ref']]); markers<-as.character(ref$NNLS$genes); stopifnot(length(markers)==450L,!anyDuplicated(markers))
mp<-read.csv(files[['map']],check.names=FALSE); stopifnot(all(c('gene_symbol','gene_id_GDC') %in% names(mp)))
# Comparar simbolos exactos y Ensembl sin version SOLO como diagnostico de cobertura.
strip<-function(v) sub('\\.[0-9]+$','',v)
ens<-strip(mp$gene_id_GDC); ok<-!duplicated(ens)&!duplicated(ens,fromLast=TRUE)
ensmap<-setNames(mp$gene_symbol[ok],ens[ok])
scgenes<-NULL
if(requireNamespace('SummarizedExperiment',quietly=TRUE) && !is.null(ref$MuSiC$sce_path)) {
 p<-ref$MuSiC$sce_path
 if(length(p)==1L && file.exists(p)) scgenes<-rownames(readRDS(p))
}
# No adivinar identificador: evaluar cada columna textual y la primera columna.
candidates<-unique(c(1L,which(!isnum)))
coverage<-do.call(rbind,lapply(candidates,function(j){
 v<-trimws(x[[j]]); v[is.na(v)]<-''
 sy<-unname(ensmap[strip(v)]); sy[!grepl('^ENSG[0-9]+(\\.[0-9]+)?$',v)]<-NA_character_
 data.frame(column=names(x)[j],n_rows=length(v),n_duplicate=sum(duplicated(v)),n_empty=sum(v==''),n_ensembl=sum(grepl('^ENSG[0-9]+(\\.[0-9]+)?$',v)),marker_symbol_exact=sum(markers %in% v),marker_via_GDC_ensembl=sum(markers %in% sy),shared_TCGA_symbol=sum(mp$gene_symbol %in% v),shared_TCGA_ensembl=sum(mp$gene_symbol %in% sy),sc_symbol_exact=if(is.null(scgenes)) NA_integer_ else sum(scgenes %in% v))
}))
write.csv(coverage,file.path(out,'05_cobertura_candidatos.csv'),row.names=FALSE)
# QC numerico de columnas candidatas; pueden incluir longitud u otras anotaciones.
qc<-do.call(rbind,lapply(which(isnum),function(j){v<-suppressWarnings(as.numeric(x[[j]])); f<-is.finite(v); data.frame(column=names(x)[j],n_missing=sum(!f),n_negative=sum(v[f]<0),n_noninteger=sum(abs(v[f]-round(v[f]))>1e-8),n_positive=sum(v[f]>0),total=sum(v[f]),min=if(any(f))min(v[f]) else NA,max=if(any(f))max(v[f]) else NA)}))
write.csv(qc,file.path(out,'06_QC_columnas_numericas.csv'),row.names=FALSE)
# Cruces exactos con GSM y titulos, no fusion automatica por coincidencia parcial.
titles<-unique(meta[meta$key=='!Sample_title',c('GSM','value')]); gsm<-unique(meta$GSM)
matchtab<-data.frame(column=names(x),GSM_exact=names(x)%in%gsm,title_exact=names(x)%in%titles$value)
write.csv(matchtab,file.path(out,'07_cruce_columnas_exacto.csv'),row.names=FALSE)
cat('\n=== COBERTURA CANDIDATA ===\n'); print(coverage,row.names=FALSE)
cat('\n=== METADATOS ===\n'); cat('GSM:',length(gsm),'\n'); print(table(meta$key)); print(head(titles,12),row.names=FALSE)
cat('\n=== CARACTERISTICAS LITERALES ===\n'); print(head(unique(meta[grepl('characteristics|source_name',meta$key),c('key','value')]),40),row.names=FALSE)
cat('\n=== CRUCE EXACTO ===\n'); print(colSums(matchtab[,c('GSM_exact','title_exact')]))
cat('\n=== QC NUMERICO ===\n'); print(head(qc,8),row.names=FALSE)
stopifnot(identical(unname(md5),unname(tools::md5sum(files))))
writeLines(c('# R04b: auditoria inicial GSE255359','No ajusta modelos ni selecciona pacientes.','Los conteos numericos enteros no prueban deduplicacion UMI.','El mapeo Ensembl mediante GDC v36 es diagnostico, no armonizacion definitiva.','No se imputan ni colapsan identificadores.','La cobertura exacta sc completa solo se informa si el SCE congelado es accesible.','Fuentes: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255359 ; https://doi.org/10.1158/1078-0432.CCR-24-1518'),file.path(out,'08_metodologia.md'))
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(out,'09_sessionInfo.txt'))
cat('[R04b] COMPLETADO: auditoria inicial, no aprobacion de cohorte\n')

options(stringsAsFactors=FALSE, scipen=999)
if (capabilities('cairo')) options(bitmapType='cairo')
if (!file.exists('README.md')) stop('Ejecutar desde raiz del repositorio')
base <- Sys.getenv('RNASEQ_DATA_DIR', 'data/processed')
if (!nzchar(base)) base <- 'data/processed'
base <- file.path(base,'GSE176078')
local_mode <- Sys.getenv('A08_LOCAL') == '1'
input_a06 <- if(local_mode) file.path(base,'contingencia_local','seurat_a06_hvg2000_local.rds') else file.path(base,'seurat_a06_hvg2000.rds')
run <- Sys.getenv('A08_RUN_ID')
if(local_mode && !startsWith(run,'windows_')) stop('RUN_ID local debe comenzar windows_')
if (!grepl('^[A-Za-z0-9_-]+$',run)) stop('A08_RUN_ID invalido')
localdir <- file.path(base,'A08',run)
docs <- file.path('docs/A_Analisis_SingleCell/08_comparacion_resoluciones',run)
figs <- file.path('figures/A_Analisis_SingleCell/08_comparacion_resoluciones',run)
res <- c('0.2','0.3','0.5','0.8'); keys <- paste0('r',res)
for(p in c(localdir,docs,figs)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
req <- c('Seurat','SeuratObject','BPCells','ggplot2')
stopifnot(all(vapply(req,requireNamespace,logical(1),quietly=TRUE)))
write_tab <- function(x,n) write.csv(x,file.path(docs,n),row.names=FALSE)
finish <- function(stage) {
 writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(docs,paste0(stage,'_sessionInfo.txt')))
 writeLines('OK',file.path(docs,paste0(stage,'_OK.txt')))
}
read_assign <- function() {
 stopifnot(file.exists(file.path(docs,'08a_OK.txt')))
 readRDS(file.path(localdir,'asignaciones.rds'))
}
plot_save <- function(p,n,w=12,h=8) ggplot2::ggsave(file.path(figs,n),p,width=w,height=h,dpi=160,bg='white',limitsize=FALSE)

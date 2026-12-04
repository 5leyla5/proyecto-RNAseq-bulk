source('scripts/A_Analisis_SingleCell/08_comun.R')
if(file.exists(file.path(localdir,'asignaciones.rds'))) stop('Ejecucion existente')
obj <- readRDS(input_a06)
stopifnot(inherits(obj,'Seurat'),identical(as.integer(dim(obj)),c(29733L,100064L)))
stopifnot(length(SeuratObject::VariableFeatures(obj))==2000L,'RNA_snn' %in% names(obj@graphs))
md <- obj[[]]; cells <- colnames(obj); md <- md[cells,,drop=FALSE]
stopifnot(all(c('Patient','celltype_major','subtype') %in% names(md)),!anyNA(md[,c('Patient','celltype_major','subtype')]),length(unique(md$Patient))==26L,length(unique(md$celltype_major))==9L)
stopifnot(identical(rownames(obj[['RNA_snn']]),cells),identical(colnames(obj[['RNA_snn']]),cells))
xy <- SeuratObject::Embeddings(obj,'umap')[cells,1:2,drop=FALSE]
stopifnot(all(is.finite(xy)))
a <- data.frame(cell=cells,Patient=md$Patient,celltype_major=md$celltype_major,subtype=md$subtype,UMAP1=xy[,1],UMAP2=xy[,2],original=as.character(SeuratObject::Idents(obj)[cells]))
stopifnot(length(unique(a$original))==(if(local_mode) 33L else 32L),!anyNA(a$original))
for (q in intersect(c('nCount_RNA','nFeature_RNA','percent.mt','Percent_mito'),names(md))) a[[q]] <- md[[q]]
ari <- function(x,y) {
 t <- table(x,y); c2 <- function(z) z*(z-1)/2
 n <- sum(t); A <- sum(c2(rowSums(t))); B <- sum(c2(colSums(t))); E <- A*B/c2(n); D <- (A+B)/2-E
 if(D==0) return(if(sum(c2(t))==A && A==B) 1 else NA_real_)
 (sum(c2(t))-E)/D
}
for(i in seq_along(res)) {
 cat('Resolucion',res[i],'\n'); set.seed(42)
 obj <- Seurat::FindClusters(obj,graph.name='RNA_snn',resolution=as.numeric(res[i]),random.seed=42,algorithm=1,verbose=FALSE)
 a[[keys[i]]] <- as.character(SeuratObject::Idents(obj)[cells]); stopifnot(!anyNA(a[[keys[i]]]))
 # Repeticiones de semilla, mismo grafo: estabilidad algoritmica, no biologica.
 for(s in c(43L,44L)) {
  obj <- Seurat::FindClusters(obj,graph.name='RNA_snn',resolution=as.numeric(res[i]),random.seed=s,algorithm=1,verbose=FALSE)
  a[[paste0(keys[i],'_s',s)]] <- as.character(SeuratObject::Idents(obj)[cells])
 }
}
check <- data.frame(n_original=length(unique(a$original)),n_recalculado=length(unique(a[['r0.5']])),ARI=ari(a$original,a[['r0.5']]))
write_tab(check,'08a_reproduccion_A06.csv')
if(!isTRUE(all.equal(check$ARI,1,tolerance=1e-12))) stop('Particion 0.5 no reproduce A06; revisar antes de continuar')
# Etiquetas originales a 0.5, aunque la numeracion de grupos hubiera cambiado.
a[['r0.5']] <- a$original
saveRDS(a,file.path(localdir,'asignaciones.rds'))
# Un solo objeto derivado, con identidades originales conservadas.
for(k in keys) obj[[paste0('A08_',k)]] <- a[[k]]
SeuratObject::Idents(obj) <- factor(a$original,levels=as.character(sort(unique(as.integer(a$original)))))
obj$seurat_clusters <- SeuratObject::Idents(obj)
# FindClusters modifica columnas RNA_snn_res.*; conservar solo las asignaciones nuevas bajo A08_* y restaurar las originales.
for(k in grep('^RNA_snn_res\\.',names(obj[[]]),value=TRUE)) if(!k %in% names(md)) obj[[k]] <- NULL
for(k in grep('^RNA_snn_res\\.',names(md),value=TRUE)) obj[[k]] <- md[[k]]
path <- file.path(localdir,'seurat_a08_resoluciones.rds'); saveRDS(obj,paste0(path,'.tmp')); stopifnot(file.rename(paste0(path,'.tmp'),path)); rm(obj); gc()
for(i in seq_along(keys)) {
 d <- a; d$cluster <- factor(d[[keys[i]]],levels=as.character(sort(unique(as.integer(d[[keys[i]]])))))
 set.seed(42); d <- d[sample.int(nrow(d)),]
 p <- ggplot2::ggplot(d,ggplot2::aes(UMAP1,UMAP2,color=cluster))+ggplot2::geom_point(size=.3,alpha=.8)+ggplot2::coord_equal()+ggplot2::theme_classic()+ggplot2::labs(title=paste('GSE176078 | Resolucion',res[i]))+ggplot2::guides(color=ggplot2::guide_legend(ncol=2,override.aes=list(size=3)))
 plot_save(p,paste0('08a_umap_',keys[i],'.png'),14,9)
}
write_tab(data.frame(resolution=res,n_cells=nrow(a),n_clusters=sapply(keys,function(k)length(unique(a[[k]]))),seed=42,algorithm=1,graph='RNA_snn',HVG=2000,PC='1:20'),'08a_parametros.csv')
finish('08a')

source('scripts/A_Analisis_SingleCell/08_comun.R');a<-read_assign()
ari<-function(x,y){t<-table(x,y);f<-function(z)z*(z-1)/2; A<-sum(f(rowSums(t)));B<-sum(f(colSums(t)));E<-A*B/f(sum(t));D<-(A+B)/2-E;if(D==0)return(if(sum(f(t))==A&&A==B)1 else NA_real_);(sum(f(t))-E)/D}
compar<-list();trans<-list();for(i in seq_along(keys))for(j in seq_along(keys)){
 x<-a[[keys[i]]];y<-a[[keys[j]]];compar[[length(compar)+1]]<-data.frame(res1=res[i],res2=res[j],ARI=ari(x,y))
 if(i<j){t<-table(x,y);d<-as.data.frame(t,stringsAsFactors=FALSE);names(d)<-c('cluster1','cluster2','n');d$res1<-res[i];d$res2<-res[j];d$fraction1<-d$n/rowSums(t)[match(d$cluster1,rownames(t))];d$fraction2<-d$n/colSums(t)[match(d$cluster2,colnames(t))];trans[[length(trans)+1]]<-d}
}
write_tab(do.call(rbind,compar),'08c_ARI_resoluciones.csv');write_tab(do.call(rbind,trans),'08c_transiciones.csv')
stab<-do.call(rbind,lapply(seq_along(keys),function(i){k<-keys[i];data.frame(resolution=res[i],seed1=c(42,42,43),seed2=c(43,44,44),ARI=c(ari(a[[k]],a[[paste0(k,'_s43')]]),ari(a[[k]],a[[paste0(k,'_s44')]]),ari(a[[paste0(k,'_s43')]],a[[paste0(k,'_s44')]])))}));write_tab(stab,'08c_ARI_semillas.csv')
# Correspondencia de los clusters prioritarios A07 con cada nueva particion.
focal<-if(local_mode) sort(unique(a$original)) else c('9','11','19','23','26','31');out<-list();for(i in seq_along(keys)){t<-table(a$original,a[[keys[i]]]);for(f in focal){d<-data.frame(resolution=res[i],original=f,new_cluster=colnames(t),n=as.integer(t[f,]),fraction_original=as.numeric(t[f,]/sum(t[f,])),fraction_new=as.numeric(t[f,]/colSums(t)));out[[length(out)+1]]<-d[d$n>0,]}};write_tab(do.call(rbind,out),'08c_clusters_prioritarios.csv')
obj<-readRDS(if(local_mode) input_a06 else file.path(base,'seurat_a07b_rowmajor_hvg2000.rds'));stopifnot(identical(as.integer(dim(obj)),c(29733L,100064L)),identical(colnames(obj),a$cell))
mat<-SeuratObject::LayerData(obj,assay='RNA',layer='data');stopifnot(inherits(mat,'IterableMatrix'),(local_mode || identical(as.character(BPCells::storage_order(mat)),'row')))
panel<-read.csv('docs/A_Analisis_SingleCell/07a_revision_marcadores/01_panel_marcadores_disponibilidad.csv');genes<-unique(c(panel$gen[panel$presente %in% TRUE],'MKI67','TYMS','PTTG1','ERBB2','GRB7','AZGP1','ADGRL4','CLEC14A'));write_tab(data.frame(gene=genes,present=genes%in%rownames(mat)),'08c_panel.csv');genes<-intersect(genes,rownames(mat));stopifnot(length(genes)>=27)
# Solo panel pequeno: nunca densificar toda la matriz.
x<-as.matrix(mat[genes,a$cell,drop=FALSE]);stopifnot(identical(colnames(x),a$cell),all(is.finite(x)))
marker<-list();for(i in seq_along(keys)){
 for(cl in unique(a[[keys[i]]])){
 idx<-which(a[[keys[i]]]==cl);m<-x[,idx,drop=FALSE];marker[[length(marker)+1]]<-data.frame(resolution=res[i],cluster=cl,gene=genes,n_cells=length(idx),mean_log=rowMeans(m),pct_detected=100*rowMeans(m>0))
 }
};d<-do.call(rbind,marker);write_tab(d,'08c_marcadores.csv')
# Escalas fijas entre resoluciones; color no es z-score ni prueba DE.
lim<-range(d$mean_log);for(r in res){z<-d[d$resolution==r,];z$cluster<-factor(z$cluster,levels=rev(as.character(sort(unique(as.integer(z$cluster))))));z$gene<-factor(z$gene,levels=genes);p<-ggplot2::ggplot(z,ggplot2::aes(gene,cluster,size=pct_detected,color=mean_log))+ggplot2::geom_point()+ggplot2::scale_size_continuous(limits=c(0,100),range=c(0,6))+ggplot2::scale_color_viridis_c(limits=lim)+ggplot2::theme_classic()+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1))+ggplot2::labs(title=paste('Marcadores | Resolucion',r),color='Media log-normalizada',size='% detectado');plot_save(p,paste0('08c_dotplot_',r,'.png'),18,13)}
finish('08c')

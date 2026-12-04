source('scripts/A_Analisis_SingleCell/08_comun.R'); a <- read_assign()
rows <- list(); sums <- list(); compositions <- list(); qc <- list()
for(i in seq_along(keys)) {
 k <- keys[i]; cl <- a[[k]]; t <- table(cl,a$celltype_major); p <- table(cl,a$Patient); s <- table(cl,a$subtype)
 n <- rowSums(t); pure <- apply(t,1,max)/n; dom <- colnames(t)[max.col(t,ties.method='first')]
 tab <- data.frame(resolution=res[i],cluster=rownames(t),n_cells=as.integer(n),dominant_type=dom,purity=as.numeric(pure),n_donors=rowSums(p>0),dominant_donor=colnames(p)[max.col(p,ties.method='first')],dominant_donor_fraction=apply(p,1,max)/n,effective_donors=1/rowSums((p/n)^2),n_subtypes=rowSums(s>0),dominant_subtype=colnames(s)[max.col(s,ties.method='first')],dominant_subtype_fraction=apply(s,1,max)/n,small_lt50=n<50)
 rows[[i]] <- tab
 sums[[i]] <- data.frame(resolution=res[i],n_clusters=nrow(t),n_cells=sum(n),min_size=min(n),median_size=median(n),max_size=max(n),n_small_lt50=sum(n<50),cells_small_lt50=sum(n[n<50]),n_single_donor=sum(rowSums(p>0)==1),n_dominant_donor_gt80=sum(apply(p,1,max)/n>.8),weighted_purity=sum(apply(t,1,max))/sum(n),median_purity=median(pure),median_donors=median(rowSums(p>0)))
 for(v in c('celltype_major','Patient','subtype')) {
  z <- table(cl,a[[v]]); d <- as.data.frame(z,stringsAsFactors=FALSE); names(d)<-c('cluster','group','n'); d$resolution<-res[i];d$variable<-v; d$fraction_cluster<-d$n/as.numeric(rowSums(z)[match(d$cluster,rownames(z))]);d$fraction_group<-d$n/as.numeric(colSums(z)[match(d$group,colnames(z))]); compositions[[length(compositions)+1]]<-d
 }
 for(v in intersect(c('nCount_RNA','nFeature_RNA','percent.mt','Percent_mito'),names(a))) {
  z <- aggregate(a[[v]],list(cluster=cl),function(x) median(x,na.rm=TRUE)); names(z)[2]<-'median';z$metric<-v;z$resolution<-res[i];qc[[length(qc)+1]]<-z
 }
}
tab<-do.call(rbind,rows); sumtab<-do.call(rbind,sums); comp<-do.call(rbind,compositions)
write_tab(tab,'08b_clusters.csv');write_tab(sumtab,'08b_resumen.csv');write_tab(comp,'08b_composicion.csv');if(length(qc))write_tab(do.call(rbind,qc),'08b_qc_mediana.csv')
for(v in c('celltype_major','Patient','subtype')) {
 for(r in res) {
 d<-comp[comp$variable==v & comp$resolution==r,];d$cluster<-factor(d$cluster,levels=as.character(sort(unique(as.integer(d$cluster)))))
 p<-ggplot2::ggplot(d,ggplot2::aes(cluster,fraction_cluster,fill=group))+ggplot2::geom_col()+ggplot2::theme_classic()+ggplot2::labs(title=paste('Composicion por',v,'|',r),y='Fraccion del cluster',x='Cluster')+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90))
 plot_save(p,paste0('08b_',v,'_',r,'.png'),15,8)
 }
}
p<-ggplot2::ggplot(tab,ggplot2::aes(factor(resolution),n_cells))+ggplot2::geom_boxplot()+ggplot2::geom_jitter(width=.15,height=0,alpha=.6)+ggplot2::scale_y_log10()+ggplot2::theme_classic()+ggplot2::labs(x='Resolucion',y='Celulas por cluster (log10)');plot_save(p,'08b_tamanos.png')
finish('08b')

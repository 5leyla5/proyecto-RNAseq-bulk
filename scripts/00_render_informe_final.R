# Ejecutar desde la raiz del repositorio. No reajusta modelos.
stopifnot(file.exists('README.md'))
for(p in c('rmarkdown','knitr','base64enc')) if(!requireNamespace(p,quietly=TRUE)) stop('Falta paquete: ',p)
if(!rmarkdown::pandoc_available(version='2.8')) {
  paths <- c(Sys.getenv('RSTUDIO_PANDOC'),file.path(Sys.getenv('ProgramFiles'),'Positron/resources/app/quarto/bin/tools'),file.path(Sys.getenv('LOCALAPPDATA'),'Programs/Positron/resources/app/quarto/bin/tools'),file.path(Sys.getenv('ProgramFiles'),'Quarto/bin/tools'))
  for(p in paths[nzchar(paths)]) if(file.exists(file.path(p,'pandoc.exe'))) {Sys.setenv(RSTUDIO_PANDOC=p); rmarkdown::find_pandoc(cache=FALSE); if(rmarkdown::pandoc_available(version='2.8')) break}
}
stopifnot(rmarkdown::pandoc_available(version='2.8'))
root <- normalizePath(getwd(),winslash='/')
dir <- file.path(root,'docs/Entrega_Final')
tmp <- tempfile('final_'); dir.create(tmp)
fragment <- rmarkdown::render(file.path(dir,'Informe_Final.Rmd'),output_format=rmarkdown::html_fragment(),output_file='fragmento.html',output_dir=tmp,knit_root_dir=root,envir=new.env(parent=globalenv()),quiet=FALSE,encoding='UTF-8')
body <- paste(readLines(fragment,encoding='UTF-8',warn=FALSE),collapse='\n')
css <- paste(readLines(file.path(dir,'estilo_informe.css'),encoding='UTF-8'),collapse='\n')
n <- function(pattern) {m <- gregexpr(pattern,body,fixed=TRUE)[[1]]; sum(m>0)}
# Pandoc puede agregar clases section y level2 al mismo div.
clases <- regmatches(body, gregexpr('class="[^"<>]*"', body, perl=TRUE))[[1]]
clases <- sub('^class="', '', clases)
clases <- sub('"$', '', clases)
paginas <- sum(vapply(strsplit(clases, '[[:space:]]+'), function(x) 'report-page' %in% x, logical(1)))
figuras <- n('data:image/png;base64,')
cat('Secciones detectadas:', paginas, '\nFiguras incrustadas:', figuras, '\n')
if(paginas != 8L || figuras != 12L) stop('Control de estructura: se esperaban 8 secciones y 12 figuras.')
html <- paste0('<!doctype html><html lang="es"><head><meta charset="UTF-8"><title>Bioinformatica II - Informe final</title><style>',css,'</style></head><body><main>',body,'</main></body></html>')
out <- file.path(dir,'Informe_Final.html'); writeLines(enc2utf8(html),out,useBytes=TRUE)
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(dir,'sessionInfo.txt'))
cat('[FINAL] HTML COMPLETADO\n',out,'\n8 secciones; 12 figuras incrustadas.\nVerificar paginacion A4 antes de guardar PDF.\n')

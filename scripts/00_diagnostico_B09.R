options(warn = 1)

cat("\nIniciando diagnostico B09\n")
flush.console()

archivo <- "scripts/B_Referencia_Celular/09_similitud_celular.R"

stopifnot(file.exists(archivo))

source(
  archivo,
  echo = TRUE,
  max.deparse.length = 500,
  print.eval = FALSE
)

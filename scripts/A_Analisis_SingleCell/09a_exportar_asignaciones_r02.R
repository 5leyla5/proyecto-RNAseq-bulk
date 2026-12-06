options(stringsAsFactors = FALSE)

entrada <- paste0(
  "data/processed/GSE176078/A08/",
  "windows_20261204_112143_2880/asignaciones.rds"
)

a <- readRDS(entrada)

stopifnot(
  nrow(a) == 100064L,
  !anyDuplicated(a$cell),
  length(unique(a$r0.2)) == 24L,
  !anyNA(a$r0.2),
  length(unique(a$Patient)) == 26L,
  length(unique(a$celltype_major)) == 9L
)

tabla <- data.frame(
  cell = a$cell,
  Patient = a$Patient,
  subtype = a$subtype,
  celltype_major = a$celltype_major,
  cluster_r02 = a$r0.2
)

salida <- "data/processed/GSE176078/A09"

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

archivo <- file.path(
  salida,
  "01_asignaciones_finales_r02.csv"
)

write.csv(
  tabla,
  archivo,
  row.names = FALSE
)

cat("\nCelulas:", nrow(tabla), "\n")
cat("Clusters:", length(unique(tabla$cluster_r02)), "\n")
cat("Donantes:", length(unique(tabla$Patient)), "\n")

cat("\nDistribucion por cluster:\n")
print(table(tabla$cluster_r02))

cat("\nArchivo generado:\n")
print(archivo)

cat("\nMD5:\n")
print(tools::md5sum(archivo))

cat("\n[EXPORTACION] OK\n")

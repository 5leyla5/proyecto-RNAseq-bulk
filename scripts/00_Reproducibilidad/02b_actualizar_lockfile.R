# ============================================================
# R02b - Registro reproducible del entorno Windows
# No instala ni actualiza paquetes.
# ============================================================

options(
  stringsAsFactors = FALSE,
  repos = c(CRAN = "https://cran.rstudio.com")
)

cat("\n[R02b] Actualizando registro de dependencias\n")

stopifnot(file.exists("renv.lock"))

salida <- "docs/00_Reproducibilidad/02_entorno"

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Versiones verificadas del entorno utilizado ------------

esperadas <- c(
  renv = "1.3.1",
  Matrix = "1.7-4",
  Seurat = "5.6.0",
  SeuratObject = "5.4.0",
  BPCells = "0.3.1",
  ggplot2 = "4.0.3",
  MuSiC = "1.0.0",
  nnls = "1.6",
  SingleCellExperiment = "1.32.0",
  SummarizedExperiment = "1.40.0",
  Biobase = "2.70.0",
  TOAST = "1.24.0",
  MCMCpack = "1.7.2",
  remotes = "2.5.0",
  rmarkdown = "2.32",
  knitr = "1.52",
  base64enc = "0.1-6",
  BiocManager = "1.30.27"
)

paquetes <- names(esperadas)

versiones <- vapply(
  paquetes,
  function(p) {
    stopifnot(requireNamespace(p, quietly = TRUE))
    as.character(packageVersion(p))
  },
  character(1)
)

normalizar <- function(x) {
  gsub("-", ".", x, fixed = TRUE)
}

stopifnot(
  all(
    normalizar(versiones) ==
      normalizar(esperadas)
  )
)

# 2. Validar procedencia de MuSiC ----------------------------

sha_esperado <- "f21fe67f5670d5e9fca0ad7550abaae3423eb59c"

music <- packageDescription("MuSiC")

stopifnot(
  identical(music$RemoteSha, sha_esperado),
  identical(music$RemoteUsername, "xuranw"),
  identical(music$RemoteRepo, "MuSiC")
)

# 3. Conservar dependencias del lockfile previo --------------

anterior <- renv::lockfile_read("renv.lock")

paquetes_registrados <- names(anterior$Packages)

solicitados <- union(
  paquetes,
  paquetes_registrados
)

# Detectar dependencias adicionales en los scripts.

dependencias <- renv::dependencies(
  path = "scripts",
  progress = FALSE,
  errors = "fatal"
)

solicitados <- sort(unique(c(
  solicitados,
  dependencias$Package
)))

solicitados <- solicitados[
  !is.na(solicitados) &
    nzchar(solicitados)
]

instalados <- installed.packages()

faltantes <- setdiff(
  solicitados,
  rownames(instalados)
)

if (length(faltantes)) {
  stop(
    "Dependencias no instaladas: ",
    paste(faltantes, collapse = ", ")
  )
}

cat("\nPaquetes solicitados:", length(solicitados), "\n")

# 4. Registrar version de Bioconductor ---------------------

bioc <- as.character(BiocManager::version())

cat("Bioconductor:", bioc, "\n")

# 5. Generar lockfile candidato -----------------------------

candidato <- tempfile(
  pattern = "renv-candidato-",
  fileext = ".lock"
)

renv::snapshot(
  project = getwd(),
  library = .libPaths(),
  lockfile = candidato,
  packages = solicitados,
  prompt = FALSE,
  force = FALSE
)

stopifnot(file.exists(candidato))

nuevo <- renv::lockfile_read(candidato)

# 6. Comprobar paquetes y versiones ------------------------

# Distinguir paquetes base de dependencias externas.

inventario <- installed.packages()

paquetes_base <- rownames(inventario)[
  which(inventario[, "Priority"] == "base")
]

no_registrados <- setdiff(
  solicitados,
  names(nuevo$Packages)
)

cat("\n=== PAQUETES NO REGISTRADOS ===\n")
print(no_registrados)

auditoria_exclusiones <- data.frame(
  paquete = no_registrados,
  pertenece_R_base = no_registrados %in% paquetes_base
)

write.csv(
  auditoria_exclusiones,
  file.path(salida, "07_paquetes_no_registrados.csv"),
  row.names = FALSE
)

faltantes_externos <- setdiff(
  no_registrados,
  paquetes_base
)

if (length(faltantes_externos)) {
  stop(
    "Dependencias externas no registradas: ",
    paste(faltantes_externos, collapse = ", ")
  )
}

stopifnot(
  all(paquetes %in% names(nuevo$Packages))
)

cat("\nValidacion de dependencias externas: OK\n")

registradas <- vapply(
  paquetes,
  function(p) nuevo$Packages[[p]]$Version,
  character(1)
)

stopifnot(
  all(
    normalizar(registradas) ==
      normalizar(esperadas)
  )
)

stopifnot(
  identical(
    nuevo$Packages$MuSiC$RemoteSha,
    sha_esperado
  )
)

# Registrar explicitamente la version Bioconductor observada.

nuevo$Bioconductor <- list(
  Version = bioc
)

renv::lockfile_write(
  nuevo,
  file = candidato
)

# 7. Auditar cambios respecto al archivo anterior -----------

todos <- sort(union(
  names(anterior$Packages),
  names(nuevo$Packages)
))

obtener_version <- function(lock, p) {
  z <- lock$Packages[[p]]

  if (is.null(z)) {
    return(NA_character_)
  }

  z$Version
}

comparacion <- data.frame(
  paquete = todos,
  version_anterior = vapply(
    todos,
    function(p) obtener_version(anterior, p),
    character(1)
  ),
  version_nueva = vapply(
    todos,
    function(p) obtener_version(nuevo, p),
    character(1)
  )
)

comparacion$estado <- ifelse(
  is.na(comparacion$version_anterior),
  "Incorporado",
  ifelse(
    is.na(comparacion$version_nueva),
    "Eliminado",
    ifelse(
      normalizar(comparacion$version_anterior) ==
        normalizar(comparacion$version_nueva),
      "Sin cambio",
      "Version modificada"
    )
  )
)

write.csv(
  comparacion,
  file.path(salida, "01_comparacion_lockfile.csv"),
  row.names = FALSE
)

# No aceptar eliminaciones silenciosas.

stopifnot(
  !any(comparacion$estado == "Eliminado")
)

# Si alguna version previa cambia, detener para revisar.

if (any(comparacion$estado == "Version modificada")) {

  print(
    comparacion[
      comparacion$estado == "Version modificada",
      ,
      drop = FALSE
    ],
    row.names = FALSE
  )

  stop(
    "Existen diferencias de versiones previas.",
    " Revisar antes de reemplazar renv.lock."
  )
}

# 8. Reemplazar lockfile solamente tras validar --------------

stopifnot(
  file.copy(
    candidato,
    "renv.lock",
    overwrite = TRUE
  )
)

final <- renv::lockfile_read("renv.lock")

stopifnot(
  identical(
    final$Packages$MuSiC$RemoteSha,
    sha_esperado
  ),
  all(paquetes %in% names(final$Packages))
)

# 9. Guardar evidencia -------------------------------------

auditoria <- data.frame(
  paquete = paquetes,
  version_instalada = versiones,
  version_registrada = registradas,
  coincide = normalizar(versiones) ==
    normalizar(registradas)
)

write.csv(
  auditoria,
  file.path(salida, "02_versiones_verificadas.csv"),
  row.names = FALSE
)

write.csv(
  dependencias,
  file.path(salida, "03_dependencias_scripts.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    indicador = c(
      "R",
      "Sistema",
      "Bioconductor",
      "MuSiC_version",
      "MuSiC_commit",
      "Paquetes_lockfile_anterior",
      "Paquetes_lockfile_nuevo",
      "Paquetes_incorporados",
      "Lockfile_MD5",
      "Restauracion_integral_probada"
    ),
    valor = c(
      as.character(getRversion()),
      R.version$platform,
      bioc,
      music$Version,
      music$RemoteSha,
      length(anterior$Packages),
      length(final$Packages),
      sum(comparacion$estado == "Incorporado"),
      unname(tools::md5sum("renv.lock")),
      "NO"
    )
  ),
  file.path(salida, "04_resumen_entorno.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "05_sessionInfo.txt")
)

writeLines(
  c(
    "# Registro del entorno Windows",
    "",
    "El lockfile registra las versiones instaladas utilizadas",
    "en los analisis y sus dependencias.",
    "",
    "Se preserva el commit exacto de MuSiC.",
    "",
    "No se instalaron ni actualizaron paquetes en R02b.",
    "Los analisis utilizaron la biblioteca personal de R.",
    "",
    "La biblioteca aislada del proyecto sigue pendiente",
    "de restauracion y prueba desde un clon limpio.",
    "",
    "El entorno Kutral debe documentarse por separado."
  ),
  file.path(salida, "06_metodologia.md")
)

writeLines(
  "OK",
  file.path(salida, "R02_OK.txt")
)

cat("\n=== RESUMEN R02b ===\n")

print(table(comparacion$estado))

cat(
  "\nPaquetes anteriores:",
  length(anterior$Packages),
  "\n"
)

cat(
  "Paquetes registrados:",
  length(final$Packages),
  "\n"
)

cat("Bioconductor:", bioc, "\n")

cat("MuSiC commit:", sha_esperado, "\n")

cat("\n[R02b] COMPLETADO\n")

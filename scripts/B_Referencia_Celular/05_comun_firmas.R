# ============================================================
# Funciones reutilizables para firmas transcriptomicas
# B05b y B05c - Exclusivamente donantes de ajuste
# ============================================================

calcular_estadisticas <- function(theta, perfiles, umbral, tipos) {

  stopifnot(
    identical(colnames(theta), perfiles$profile_id),
    all(is.finite(theta)),
    all(theta >= 0)
  )

  sel <- perfiles$n_cells >= umbral

  p <- perfiles[sel, , drop = FALSE]
  m <- theta[, sel, drop = FALSE]

  media <- deteccion <- matrix(
    NA_real_,
    nrow = nrow(m),
    ncol = length(tipos),
    dimnames = list(rownames(m), tipos)
  )

  cobertura <- setNames(
    integer(length(tipos)),
    tipos
  )

  for (k in tipos) {

    idx <- which(p$celltype_major == k)

    cobertura[k] <- length(idx)

    if (length(idx) < 2L) {
      stop("Menos de dos perfiles disponibles para: ", k)
    }

    x <- m[, idx, drop = FALSE]

    media[, k] <- rowMeans(x)

    deteccion[, k] <- rowMeans(x > 0)
  }

  tablas <- lapply(tipos, function(k) {

    otros <- media[
      , setdiff(tipos, k), drop = FALSE
    ]

    segundo <- apply(otros, 1, max)

    objetivo <- media[, k]

    fc <- rep(NA_real_, length(objetivo))

    positivos <- segundo > 0

    fc[positivos] <-
      objetivo[positivos] / segundo[positivos]

    fc[objetivo > 0 & segundo == 0] <- Inf

    data.frame(
      gene = rownames(media),
      celltype_major = k,
      mean_relative = objetivo,
      max_other = segundo,
      diferencia = objetivo - segundo,
      SecondFC = fc,
      deteccion = deteccion[, k],
      n_donantes = unname(cobertura[k])
    )
  })

  tabla <- do.call(rbind, tablas)

  rownames(tabla) <- NULL

  # Prefijos operativos, no anotacion funcional exhaustiva

  tabla$mitocondrial <- grepl(
    "^MT-",
    tabla$gene
  )

  tabla$ribosomal <- grepl(
    "^RP[LS][0-9]|^RPLP[0-9]",
    tabla$gene
  )

  # Tamano de biblioteca por tipo, con igual peso por donante

  library_size <- vapply(
    tipos,
    function(k) {

      mean(
        p$mean_UMI_per_cell[
          p$celltype_major == k
        ]
      )
    },
    numeric(1)
  )

  list(
    tabla = tabla,
    media = media,
    cobertura = cobertura,
    library_size = library_size,
    genes_detectados = rownames(m)[rowSums(m) > 0],
    perfiles = p
  )
}

# Seleccionar genes dentro del conjunto de ajuste ------------

seleccionar_firma <- function(est, estrategia, top_n, tipos) {

  if (estrategia == "S5") {

    return(list(
      genes = est$genes_detectados,
      marcadores = NULL,
      completo = TRUE,
      por_tipo = setNames(
        rep(NA_integer_, length(tipos)),
        tipos
      )
    ))
  }

  stopifnot(
    estrategia %in% c("S1", "S2", "S3", "S4"),
    top_n > 0
  )

  seleccion <- lapply(tipos, function(k) {

    x <- est$tabla[
      est$tabla$celltype_major == k &
      est$tabla$diferencia > 0,
      ,
      drop = FALSE
    ]

    if (estrategia %in% c("S2", "S3", "S4")) {

      x <- x[
        !is.na(x$SecondFC) &
        x$SecondFC >= 2,
        ,
        drop = FALSE
      ]
    }

    if (estrategia %in% c("S3", "S4")) {

      x <- x[
        x$deteccion >= 0.5,
        ,
        drop = FALSE
      ]
    }

    if (estrategia == "S4") {

      x <- x[
        !x$mitocondrial &
        !x$ribosomal,
        ,
        drop = FALSE
      ]
    }

    x <- x[
      order(
        -x$diferencia,
        -x$deteccion,
        x$gene,
        method = "radix"
      ),
      ,
      drop = FALSE
    ]

    x <- head(x, top_n)

    x$rank <- seq_len(nrow(x))

    x
  })

  names(seleccion) <- tipos

  por_tipo <- vapply(
    seleccion,
    nrow,
    integer(1)
  )

  marcadores <- do.call(rbind, seleccion)

  rownames(marcadores) <- NULL

  list(
    genes = sort(unique(marcadores$gene)),
    marcadores = marcadores,
    completo = all(por_tipo == top_n),
    por_tipo = por_tipo
  )
}

# Diagnostico matricial -------------------------------------

diagnosticar_matriz <- function(A) {

  stopifnot(
    all(is.finite(A)),
    all(A >= 0)
  )

  if (nrow(A) == 0L) {
    return(NULL)
  }

  normas <- sqrt(colSums(A^2))

  if (any(normas == 0)) {
    return(NULL)
  }

  A_unit <- sweep(A, 2, normas, "/")

  coseno <- crossprod(A_unit)

  coseno[] <- pmin(pmax(coseno, 0), 1)

  diag(coseno) <- 1

  fuera_diag <- coseno[upper.tri(coseno)]

  sv <- svd(
    A,
    nu = 0,
    nv = 0
  )$d

  sv_unit <- svd(
    A_unit,
    nu = 0,
    nv = 0
  )$d

  rango_svd <- function(d, n, p) {

    sum(
      d > max(n, p) *
        max(d) *
        .Machine$double.eps
    )
  }

  rango <- rango_svd(
    sv,
    nrow(A),
    ncol(A)
  )

  rango_unit <- rango_svd(
    sv_unit,
    nrow(A_unit),
    ncol(A_unit)
  )

  condicion <- if (rango < ncol(A)) {
    Inf
  } else {
    max(sv) / min(sv)
  }

  condicion_unit <- if (rango_unit < ncol(A)) {
    Inf
  } else {
    max(sv_unit) / min(sv_unit)
  }

  list(
    coseno = coseno,
    coseno_medio = mean(fuera_diag),
    coseno_maximo = max(fuera_diag),
    rango = rango,
    condicion = condicion,
    condicion_columnas_unitarias = condicion_unit
  )
}

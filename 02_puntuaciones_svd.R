# =============================================================================
# 02_puntuaciones_svd.R
# Etapa 3: Cálculo de puntuaciones de módulos celulares mediante SVD
# (metodología eigengene descrita en Langfelder & Horvath 2007, usada en Lewis 2019)
#
# Método: para cada firma (módulo), se calcula el primer componente de la SVD
#   de la submatriz de genes del módulo (muestras × genes). Este componente
#   equivale al "eigengene" de WGCNA. La dirección se fija para que sea
#   positivamente correlacionada con la expresión media del módulo.
#
# Nota: las células plasmáticas se excluyen porque no aparecen en la Table S4.
# =============================================================================
# Instrucciones:
#   1. Ejecuta primero 01_carga_datos.R para generar datos_preprocesados.RData.
#   2. Session > Set Working Directory > To Source File Location.
#   3. Ejecuta este script completo.
#   4. Revisa el resumen de cobertura génica que se imprime al final.
# =============================================================================

library(dplyr)
library(readr)

message("=== ETAPA 3: Puntuaciones SVD por módulo celular ===\n")

# -----------------------------------------------------------------------------
# 1. CARGAR DATOS PREPROCESADOS
# -----------------------------------------------------------------------------
if (!file.exists("lewis_replication/datos/datos_preprocesados.RData")) {
  stop("No se encontró datos/datos_preprocesados.RData. Ejecuta primero 01_carga_datos.R.")
}
load("lewis_replication/datos/datos_preprocesados.RData")
message(sprintf("Cargado: %d genes x %d muestras | %d tipos celulares en Table S4",
  nrow(mat_ok), ncol(mat_ok), length(unique(firmas_raw$Celltype))))

# -----------------------------------------------------------------------------
# 2. FUNCIÓN: EIGENGENE (SVD) DE UN MÓDULO
# -----------------------------------------------------------------------------
# Entrada:
#   mat_expr   — matriz genes x muestras (log2-normalizada)
#   genes_mod  — vector de símbolos de gen de la firma
# Salida: lista con el score por muestra y estadísticas de cobertura

calc_eigengene <- function(mat_expr, genes_mod) {
  genes_ok <- intersect(genes_mod, rownames(mat_expr))
  n_ok     <- length(genes_ok)
  n_total  <- length(genes_mod)

  if (n_ok < 3) {
    warning(sprintf(
      "Solo %d/%d genes encontrados; score devuelto como NA.", n_ok, n_total
    ))
    return(list(
      score             = rep(NA_real_, ncol(mat_expr)),
      n_genes_total     = n_total,
      n_genes_ok        = n_ok,
      genes_faltantes   = setdiff(genes_mod, rownames(mat_expr)),
      var_explicada_pc1 = NA_real_
    ))
  }

  # Submatriz de genes del módulo (genes_ok × muestras)
  X <- mat_expr[genes_ok, , drop = FALSE]

  # Centrar por gen (restar la media de cada gen entre muestras)
  X_cent <- X - rowMeans(X)

  # SVD sobre la traspuesta (muestras × genes)
  # U: muestras × k,  D: valores singulares,  V: genes × k
  sv <- svd(t(X_cent), nu = 1, nv = 0)
  score <- sv$u[, 1]  # primer vector singular = eigengene

  # Convención de signo: positivo = alta expresión media del módulo
  media_mod <- colMeans(X)
  if (cor(score, media_mod, use = "complete.obs") < 0) score <- -score

  # Varianza explicada por PC1
  var_pc1 <- (sv$d[1]^2) / sum(sv$d^2) * 100

  list(
    score             = score,
    n_genes_total     = n_total,
    n_genes_ok        = n_ok,
    genes_faltantes   = setdiff(genes_mod, rownames(mat_expr)),
    var_explicada_pc1 = round(var_pc1, 1)
  )
}

# -----------------------------------------------------------------------------
# 3. TIPOS CELULARES A INCLUIR (sin células plasmáticas)
# -----------------------------------------------------------------------------
# Nombres exactos según la columna Celltype de la Table S4.
# Nota: las células plasmáticas se excluyen de esta réplica porque no aparecen
#       en la Table S4; es una limitación declarada frente al paper original.

tipos_objetivo <- c(
  # Linfocitos B
  "CD19+ B Cells",
  # Linfocitos T (CD4+)
  "CD4+ T Cells",
  "CD4+CD25+CD45RA+ naive regulatory T cells",
  "CD4+CD25+CD45RA- memory regulatory T cells",
  "CD4+CD25-CD45RA+ naive conventional T cells",
  "CD4+CD25-CD45RA- memory conventional T cells",
  # Linfocitos T (otros)
  "CD8+ T Cells",
  "gamma delta positive T cells",
  # NK y pDC
  "Natural Killer Cells",
  "Dendritic Cells - plasmacytoid",
  # Monocitos / macrófagos
  "CD14+ Monocytes",
  "CD14+CD16+ Monocytes",
  "CD14+CD16- Monocytes",
  "CD14-CD16+ Monocytes",
  # Mastocitos y granulocitos
  "Mast cell",
  "Basophils",
  "Eosinophils",
  "Neutrophils",
  # Células estromales / endoteliales
  "Synoviocyte",
  "Fibroblast - skin",
  "Endothelial Cells - Lymphatic",
  "Endothelial Cells - Microvascular",
  # Progenitores
  "CD34+ Progenitors"
)

# Verificar que todos los tipos están en la tabla
tipos_en_tabla <- unique(firmas_raw$Celltype)
tipos_faltantes <- setdiff(tipos_objetivo, tipos_en_tabla)
if (length(tipos_faltantes) > 0) {
  warning(paste(
    "Los siguientes tipos no están en la Table S4 y se omitirán:",
    paste(tipos_faltantes, collapse = ", ")
  ))
  tipos_objetivo <- intersect(tipos_objetivo, tipos_en_tabla)
}
message(sprintf("Tipos celulares a procesar: %d\n", length(tipos_objetivo)))

# -----------------------------------------------------------------------------
# 4. CALCULAR EIGENGENES
# -----------------------------------------------------------------------------
message("Calculando eigengenes...")

scores_lista  <- vector("list", length(tipos_objetivo))
resumen_lista <- vector("list", length(tipos_objetivo))

for (i in seq_along(tipos_objetivo)) {
  tipo <- tipos_objetivo[i]

  genes_mod <- firmas_raw %>%
    filter(Celltype == tipo) %>%
    pull(Gene)

  res <- calc_eigengene(mat_ok, genes_mod)

  scores_lista[[i]]  <- res$score
  resumen_lista[[i]] <- data.frame(
    Celltype          = tipo,
    n_genes_tabla     = res$n_genes_total,
    n_genes_encontrado = res$n_genes_ok,
    n_genes_faltante  = res$n_genes_total - res$n_genes_ok,
    pct_cobertura     = round(100 * res$n_genes_ok / res$n_genes_total, 1),
    var_explicada_pc1 = res$var_explicada_pc1,
    stringsAsFactors  = FALSE
  )

  flag <- if (res$n_genes_ok < res$n_genes_total) " ⚠" else ""
  message(sprintf(
    "  %-52s %3d/%3d genes (%5.1f%%)  PC1: %4.1f%%%s",
    tipo, res$n_genes_ok, res$n_genes_total,
    100 * res$n_genes_ok / res$n_genes_total,
    ifelse(is.na(res$var_explicada_pc1), 0, res$var_explicada_pc1),
    flag
  ))
}

# -----------------------------------------------------------------------------
# 5. CONSTRUIR TABLA DE PUNTUACIONES
# -----------------------------------------------------------------------------
message("\nConstruyendo tabla de puntuaciones...")

# Nombres de columna: tipo celular simplificado (válido como nombre en R)
nombres_col <- make.names(tipos_objetivo)
# Verificar unicidad
if (any(duplicated(nombres_col))) {
  nombres_col <- paste0("mod_", seq_along(tipos_objetivo))
  warning("Nombres de columna simplificados a 'mod_1', 'mod_2', etc.")
}

# Mapa tipo → nombre de columna (guardar para referencia)
mapa_nombres <- data.frame(
  col_r   = nombres_col,
  Celltype = tipos_objetivo,
  stringsAsFactors = FALSE
)

# Data frame de puntuaciones (muestras × tipos)
scores_mat <- do.call(cbind, scores_lista)
colnames(scores_mat) <- nombres_col

scores_df <- as.data.frame(scores_mat)
scores_df <- cbind(
  data.frame(
    sample    = colnames(mat_ok),
    Pathotype = meta_ok$Pathotype,
    stringsAsFactors = FALSE
  ),
  scores_df
)

# Resumen de cobertura
resumen_cob <- do.call(rbind, resumen_lista)

message("\n--- Resumen de cobertura génica ---")
print(resumen_cob %>% arrange(pct_cobertura))

# -----------------------------------------------------------------------------
# 6. VERIFICACIÓN RÁPIDA
# -----------------------------------------------------------------------------
message("\n--- Verificación rápida ---")
message("Distribución de scores de CD19+ B Cells por patotipo:")
col_b <- nombres_col[tipos_objetivo == "CD19+ B Cells"]
print(tapply(scores_df[[col_b]], scores_df$Pathotype, summary))

message("\nDistribución de scores de Synoviocyte por patotipo:")
col_s <- nombres_col[tipos_objetivo == "Synoviocyte"]
print(tapply(scores_df[[col_s]], scores_df$Pathotype, summary))

# Esperar patrón: Lymphoid > Myeloid > Fibroid para B cells
# y Fibroid > Myeloid > Lymphoid para Synoviocyte
media_b <- tapply(scores_df[[col_b]], scores_df$Pathotype, mean, na.rm = TRUE)
message(sprintf(
  "  B cells: Lymphoid=%.3f, Myeloid=%.3f, Fibroid=%.3f  [esperado: L>M>F]",
  media_b["Lymphoid"], media_b["Myeloid"], media_b["Fibroid"]
))

# -----------------------------------------------------------------------------
# 7. GUARDAR RESULTADOS
# -----------------------------------------------------------------------------
message("\n--- Guardando resultados ---")

# RData principal para los scripts siguientes (Paneles 1C, 1E, 2A)
save(scores_df, resumen_cob, mapa_nombres, meta_ok,
     file = "lewis_replication/datos/puntuaciones_svd.RData")
message("  lewis_replication/datos/puntuaciones_svd.RData")

# CSV para exploración manual
write_csv(scores_df, "lewis_replication/datos/puntuaciones_svd.csv")
message("  lewis_replication/datos/puntuaciones_svd.csv")

write_csv(resumen_cob, "lewis_replication/datos/cobertura_genica.csv")
message("  lewis_replication/datos/cobertura_genica.csv")

write_csv(mapa_nombres, "lewis_replication/datos/mapa_nombres_col.csv")
message("  lewis_replication/datos/mapa_nombres_col.csv  (tipo celular ↔ nombre de columna en R)")

message("\n=== Etapa 3 completada. Continúa con 03_panel_1C.R ===")

# =============================================================================
# 04_panel_1E.R
# Etapa 5: Panel 1E — Heatmap con clustering jerárquico de módulos celulares
#
# Réplica de: Lewis et al. 2019, Cell Reports 28:2455–2470, Figura 1E
#
# Según los STAR Methods, el paper agrupa los scores de los módulos celulares
# FANTOM5 con ComplexHeatmap (v1.14.0), distancia euclídea y linkage de Ward.
# Aquí usamos Ward.D2 (implementación correcta de Ward en R) en filas y columnas.
#
# Filas    = módulos celulares (tipos celulares de la Table S4)
# Columnas = muestras sinoviales con patotipo asignado (se excluyen Ungraded)
# Las células plasmáticas NO se incluyen: su firma no está en la Table S4.
#
# El "collapsed module space" de la figura original se representa aquí con el
# dendrograma de filas y las etiquetas de tipo celular a la derecha.
# =============================================================================
# IMPORTANTE: este script NO se ha podido ejecutar en el entorno del asistente
# (no hay acceso a los datos ni a R para Windows). Si aparece algún error,
# copia el mensaje completo de la consola y repórtalo para corregirlo.
# =============================================================================
# Instrucciones:
#   1. Ejecuta primero 01_carga_datos.R y 02_puntuaciones_svd.R.
#   2. Session > Set Working Directory > To Source File Location.
#   3. Instala los paquetes si no los tienes (solo la primera vez):
#        install.packages("BiocManager")
#        BiocManager::install("ComplexHeatmap")
#        install.packages(c("circlize", "dplyr", "readr"))
#   4. Ejecuta el script completo. Se generan:
#        resultados/panel_1E.pdf
#        resultados/panel_1E.png  (300 dpi)
#        resultados/tabla_1E_orden_muestras.csv
#        resultados/tabla_1E_clusters_modulos.csv
# =============================================================================

library(ComplexHeatmap)
library(circlize)   # colorRamp2
library(dplyr)
library(readr)
library(grid)

dir.create("resultados", showWarnings = FALSE)
message("=== Panel 1E: clustering jerárquico de módulos celulares ===\n")

# -----------------------------------------------------------------------------
# 1. CARGAR PUNTUACIONES
# -----------------------------------------------------------------------------
if (!file.exists("lewis_replication/datos/puntuaciones_svd.RData")) {
  stop("No se encontró datos/puntuaciones_svd.RData. Ejecuta primero 02_puntuaciones_svd.R.")
}
load("lewis_replication/datos/puntuaciones_svd.RData")
if (!exists("mapa_nombres")) {
  stop("No se encontró mapa_nombres. Vuelve a ejecutar 02_puntuaciones_svd.R.")
}

# -----------------------------------------------------------------------------
# 2. FILTRAR MUESTRAS SIN PATOTIPO (Ungraded)
# -----------------------------------------------------------------------------
niveles_pat <- c("Lymphoid", "Myeloid", "Fibroid")

df_ok <- scores_df %>%
  filter(!is.na(Pathotype), Pathotype %in% niveles_pat) %>%
  mutate(Pathotype = factor(Pathotype, levels = niveles_pat))

message(sprintf("Muestras con patotipo: %d (excluidas %d Ungraded/NA)",
  nrow(df_ok), nrow(scores_df) - nrow(df_ok)))
print(table(df_ok$Pathotype))

# -----------------------------------------------------------------------------
# 3. MATRIZ MÓDULOS x MUESTRAS
# -----------------------------------------------------------------------------
cols_score <- setdiff(colnames(df_ok), c("sample", "Pathotype"))

# Transponer: scores_df es muestras x módulos -> queremos módulos x muestras
mat <- t(as.matrix(df_ok[, cols_score, drop = FALSE]))
colnames(mat) <- df_ok$sample
storage.mode(mat) <- "numeric"

# Excluir módulos con todos los valores NA (menos de 3 genes encontrados)
filas_na <- apply(mat, 1, function(x) all(is.na(x)))
if (any(filas_na)) {
  message("Módulos excluidos (todos NA): ",
          paste(rownames(mat)[filas_na], collapse = ", "))
}
mat <- mat[!filas_na, , drop = FALSE]

# -----------------------------------------------------------------------------
# 4. ESCALADO POR FILA (z-score de cada módulo entre muestras)
# -----------------------------------------------------------------------------
# Así los módulos son comparables entre sí: cada fila queda con media 0 y DE 1.
mat_z <- t(scale(t(mat)))

# Excluir filas sin varianza (el z-score sería NaN) y las que sigan con NA
filas_malas <- apply(mat_z, 1, function(x) all(!is.finite(x)) || any(is.na(x)))
if (any(filas_malas)) {
  message("Módulos excluidos (sin varianza o con NA tras escalar): ",
          paste(rownames(mat_z)[filas_malas], collapse = ", "))
}
mat_z <- mat_z[!filas_malas, , drop = FALSE]
message(sprintf("Matriz final del heatmap: %d módulos x %d muestras\n",
  nrow(mat_z), ncol(mat_z)))

# -----------------------------------------------------------------------------
# 5. ETIQUETAS SIMPLIFICADAS DE TIPO CELULAR
# -----------------------------------------------------------------------------
etiquetas_simples <- c(
  "CD19+ B Cells"                                 = "B cells (CD19+)",
  "CD4+ T Cells"                                  = "CD4+ T cells",
  "CD4+CD25+CD45RA+ naive regulatory T cells"     = "Treg naive",
  "CD4+CD25+CD45RA- memory regulatory T cells"    = "Treg memory",
  "CD4+CD25-CD45RA+ naive conventional T cells"   = "T conv. naive",
  "CD4+CD25-CD45RA- memory conventional T cells"  = "T conv. memory",
  "CD8+ T Cells"                                  = "CD8+ T cells",
  "gamma delta positive T cells"                  = "γδ T cells",
  "Natural Killer Cells"                          = "NK cells",
  "Dendritic Cells - plasmacytoid"                = "pDC",
  "CD14+ Monocytes"                               = "Monocytes CD14+",
  "CD14+CD16+ Monocytes"                          = "Monocytes CD14+CD16+",
  "CD14+CD16- Monocytes"                          = "Monocytes CD14+CD16-",
  "CD14-CD16+ Monocytes"                          = "Monocytes CD14-CD16+",
  "Mast cell"                                     = "Mast cells",
  "Basophils"                                     = "Basophils",
  "Eosinophils"                                   = "Eosinophils",
  "Neutrophils"                                   = "Neutrophils",
  "Synoviocyte"                                   = "Synoviocyte",
  "Fibroblast - skin"                             = "Fibroblasts (skin)",
  "Endothelial Cells - Lymphatic"                 = "Endothelial (lymphatic)",
  "Endothelial Cells - Microvascular"             = "Endothelial (microvasc.)",
  "CD34+ Progenitors"                             = "CD34+ progenitors"
)

# col_r -> Celltype original -> etiqueta simplificada (si no hay, usa el original)
celltype_fila <- mapa_nombres$Celltype[match(rownames(mat_z), mapa_nombres$col_r)]
celltype_fila[is.na(celltype_fila)] <- rownames(mat_z)[is.na(celltype_fila)]
etiqueta_fila <- unname(etiquetas_simples[celltype_fila])
etiqueta_fila[is.na(etiqueta_fila)] <- celltype_fila[is.na(etiqueta_fila)]

# -----------------------------------------------------------------------------
# 6. CLUSTERING JERÁRQUICO (euclídea + Ward.D2), igual que el paper
# -----------------------------------------------------------------------------
# Se calcula fuera del heatmap para poder exportar el orden exacto.
hc_col  <- hclust(dist(t(mat_z), method = "euclidean"), method = "ward.D2")
hc_fila <- hclust(dist(mat_z,    method = "euclidean"), method = "ward.D2")

# -----------------------------------------------------------------------------
# 7. COLORES Y ANOTACIONES
# -----------------------------------------------------------------------------
col_patotipo <- c(Lymphoid = "#2166AC", Myeloid = "#D6604D", Fibroid = "#4DAC26")

# Escala divergente azul-blanco-rojo centrada en 0 (límite simétrico en ±2 DE)
lim <- 2
col_fun <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B"))

anot_sup <- HeatmapAnnotation(
  Patotipo = df_ok$Pathotype,
  col = list(Patotipo = col_patotipo),
  annotation_name_side = "left",
  annotation_legend_param = list(Patotipo = list(title = "Patotipo")),
  simple_anno_size = unit(4, "mm")
)

# -----------------------------------------------------------------------------
# 8. HEATMAP
# -----------------------------------------------------------------------------
ht <- Heatmap(
  mat_z,
  name                 = "Score (z)",
  col                  = col_fun,
  top_annotation       = anot_sup,
  cluster_columns      = hc_col,
  cluster_rows         = hc_fila,
  show_column_dend     = TRUE,
  show_row_dend        = TRUE,
  row_dend_side        = "left",
  row_labels           = etiqueta_fila,
  row_names_side       = "right",
  row_names_gp         = gpar(fontsize = 9),
  show_column_names    = FALSE,
  column_title         = "Muestras sinoviales (clustering: euclídea, Ward.D2)",
  column_title_side    = "bottom",
  column_title_gp      = gpar(fontsize = 10),
  row_title            = "Módulos celulares (FANTOM5)",
  row_title_gp         = gpar(fontsize = 10),
  column_dend_height   = unit(20, "mm"),
  row_dend_width       = unit(20, "mm"),
  heatmap_legend_param = list(title = "Score (z)", at = c(-2, -1, 0, 1, 2))
)

titulo <- "Figura 1E — Réplica: Clustering jerárquico de módulos celulares"

dibujar <- function() {
  draw(ht,
       column_title    = titulo,
       column_title_gp = gpar(fontsize = 14, fontface = "bold"),
       merge_legend    = TRUE,
       heatmap_legend_side    = "right",
       annotation_legend_side = "right")
}

# -----------------------------------------------------------------------------
# 9. GUARDAR FIGURAS
# -----------------------------------------------------------------------------
pdf("lewis_replication/resultados/panel_1E.pdf", width = 12, height = 8)
dibujar()
dev.off()
message("  lewis_replication/resultados/panel_1E.pdf")

png("lewis_replication/resultados/panel_1E.png", width = 12, height = 8, units = "in", res = 300)
dibujar()
dev.off()
message("  lewis_replication/resultados/panel_1E.png")

# Mostrar también en el panel Plots de RStudio
dibujar()

# -----------------------------------------------------------------------------
# 10. TABLAS DE ORDEN / CLUSTERS
# -----------------------------------------------------------------------------
# Orden de columnas y asignación a 3 clusters (para comparar con los patotipos)
k_col <- 3
cl_col <- cutree(hc_col, k = k_col)

orden_muestras <- data.frame(
  sample          = colnames(mat_z)[hc_col$order],
  Pathotype       = as.character(df_ok$Pathotype)[hc_col$order],
  orden_clustering = seq_along(hc_col$order),
  cluster_k3      = cl_col[hc_col$order],
  stringsAsFactors = FALSE
)
write_csv(orden_muestras, "lewis_replication/resultados/tabla_1E_orden_muestras.csv")
message("  lewis_replication/resultados/tabla_1E_orden_muestras.csv")

# Módulos: orden en el dendrograma y rama principal (k = 2)
cl_fila <- cutree(hc_fila, k = 2)
media_por_pat <- sapply(niveles_pat, function(p) {
  rowMeans(mat_z[, df_ok$Pathotype == p, drop = FALSE])
})
media_por_pat <- matrix(media_por_pat, nrow = nrow(mat_z),
                        dimnames = list(rownames(mat_z), niveles_pat))

tabla_modulos <- data.frame(
  col_r          = rownames(mat_z),
  Celltype       = celltype_fila,
  etiqueta       = etiqueta_fila,
  rama_dendro    = cl_fila,
  orden_dendro   = match(seq_len(nrow(mat_z)), hc_fila$order),
  z_Lymphoid     = round(media_por_pat[, "Lymphoid"], 3),
  z_Myeloid      = round(media_por_pat[, "Myeloid"], 3),
  z_Fibroid      = round(media_por_pat[, "Fibroid"], 3),
  stringsAsFactors = FALSE
) %>% arrange(orden_dendro)
write_csv(tabla_modulos, "lewis_replication/resultados/tabla_1E_clusters_modulos.csv")
message("  lewis_replication/resultados/tabla_1E_clusters_modulos.csv")

# -----------------------------------------------------------------------------
# 11. RESUMEN EN CONSOLA
# -----------------------------------------------------------------------------
message("\n--- Concordancia clusters de muestras (k = 3) vs patotipo ---")
print(table(Cluster = cl_col, Patotipo = df_ok$Pathotype))

message("\n--- Ramas principales del dendrograma de módulos (k = 2) ---")
for (r in sort(unique(cl_fila))) {
  sub <- tabla_modulos %>% filter(rama_dendro == r)
  dif <- mean(sub$z_Lymphoid) - mean(sub$z_Fibroid)
  asociada <- ifelse(dif > 0,
                     "Lymphoid (mayor score en Lymphoid que en Fibroid)",
                     "Fibroid (mayor score en Fibroid que en Lymphoid)")
  message(sprintf("\nRama %d -> asociada a %s  [z medio L=%.2f, M=%.2f, F=%.2f]",
    r, asociada, mean(sub$z_Lymphoid), mean(sub$z_Myeloid), mean(sub$z_Fibroid)))
  for (i in seq_len(nrow(sub))) {
    message(sprintf("   %-26s L=%6.2f  M=%6.2f  F=%6.2f",
      sub$etiqueta[i], sub$z_Lymphoid[i], sub$z_Myeloid[i], sub$z_Fibroid[i]))
  }
}

message("\nPatrón esperado según el paper: módulos inmunes (B cells, T cells, pDC,")
message("monocitos) con scores altos en Lymphoid/Myeloid, y Synoviocyte/fibroblastos")
message("con scores altos en Fibroid. Compara con la Figura 1E original.")
message("\n=== Panel 1E completado.")

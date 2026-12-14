# =============================================================================
# 03_panel_1C.R
# Etapa 4: Panel 1C — Boxplots de puntuaciones por patotipo
#                      + ANOVA de una vía con post-hoc Bonferroni
#
# Réplica de: Lewis et al. 2019, Cell Reports 28:2455–2470, Figura 1C
#
# El paper compara los scores de cada módulo celular entre los tres patotipos
# (Lympho-myeloid, Diffuse-myeloid, Pauci-immune fibroid) usando ANOVA de una
# vía con post-test de Bonferroni. Las células plasmáticas se excluyen porque
# su firma no está en la Table S4; esta limitación se anota en los resultados.
#
# Resultados esperados (Figura 1C del paper):
#   - B cells:   Lymphoid > Myeloid y Lymphoid > Fibroid (p significativos)
#   - Monocitos: Myeloid > Fibroid (p significativo)
#   - Sinoviocito: Fibroid > Lymphoid y Fibroid > Myeloid
# =============================================================================
# Instrucciones:
#   1. Ejecuta primero 01_carga_datos.R y 02_puntuaciones_svd.R.
#   2. Session > Set Working Directory > To Source File Location.
#   3. Instala los paquetes si no los tienes:
#      install.packages(c("ggplot2", "ggpubr", "dplyr", "tidyr", "patchwork"))
#   4. Ejecuta el script completo. El gráfico se guarda en resultados/panel_1C.pdf
#      y resultados/panel_1C.png, y la tabla de p-valores en resultados/tabla_1C.csv.
# =============================================================================

library(ggplot2)
library(ggpubr)      # stat_compare_means, geom_signif
library(dplyr)
library(tidyr)
library(patchwork)   # composición de múltiples ggplots

dir.create("resultados", showWarnings = FALSE)
message("=== Panel 1C: ANOVA + boxplots por patotipo ===\n")

# -----------------------------------------------------------------------------
# 1. CARGAR PUNTUACIONES
# -----------------------------------------------------------------------------
if (!file.exists("lewis_replication/datos/puntuaciones_svd.RData")) {
  stop("No se encontró datos/puntuaciones_svd.RData. Ejecuta primero 02_puntuaciones_svd.R.")
}
load("lewis_replication/datos/puntuaciones_svd.RData")
message(sprintf("Cargadas: %d muestras x %d módulos celulares",
  nrow(scores_df), ncol(scores_df) - 2))

# -----------------------------------------------------------------------------
# 2. TIPOS CELULARES PARA PANEL 1C
# -----------------------------------------------------------------------------
# El paper muestra explícitamente en la Fig. 1C los scores de:
#   B cells, Monocitos (CD14+, CD14+CD16+), Sinoviocito, Mastocito, Células T.
# Usamos todos los disponibles (sin células plasmáticas) para un análisis
# completo; puedes filtrar los que quieras en la sección de figuras.

# Verificar que tenemos el mapa de nombres
if (!exists("mapa_nombres")) {
  stop("No se encontró mapa_nombres. Vuelve a ejecutar 02_puntuaciones_svd.R.")
}

# Columnas de scores (excluyendo sample y Pathotype)
cols_score <- setdiff(colnames(scores_df), c("sample", "Pathotype"))
message(sprintf("Módulos disponibles: %d\n", length(cols_score)))

# -----------------------------------------------------------------------------
# 3. ANOVA + POST-HOC BONFERRONI PARA TODOS LOS MÓDULOS
# -----------------------------------------------------------------------------
message("Calculando ANOVA de una vía con post-hoc Bonferroni para cada módulo...")

resultados_anova <- lapply(cols_score, function(col) {
  df_tmp <- scores_df %>%
    filter(!is.na(Pathotype)) %>%
    select(Pathotype, score = all_of(col))

  # --- ANOVA ---
  fit <- aov(score ~ Pathotype, data = df_tmp)
  s   <- summary(fit)
  p_anova <- s[[1]][["Pr(>F)"]][1]

  # --- Post-hoc Bonferroni ---
  ph <- tryCatch(
    pairwise.t.test(df_tmp$score, df_tmp$Pathotype,
                    p.adjust.method = "bonferroni"),
    error = function(e) NULL
  )

  if (!is.null(ph)) {
    # Extraer comparaciones pairwise
    p_mat <- ph$p.value
    p_LM  <- p_mat["Myeloid",   "Lymphoid"]
    p_LF  <- p_mat["Fibroid",   "Lymphoid"]
    p_MF  <- p_mat["Fibroid",   "Myeloid"]
    if (is.na(p_LM)) p_LM <- p_mat["Lymphoid", "Myeloid"]
    if (is.na(p_LF)) p_LF <- p_mat["Lymphoid", "Fibroid"]
    if (is.na(p_MF)) p_MF <- p_mat["Myeloid",  "Fibroid"]
  } else {
    p_LM <- p_LF <- p_MF <- NA_real_
  }

  # Medias por grupo
  medias <- df_tmp %>%
    group_by(Pathotype) %>%
    summarise(media = mean(score, na.rm = TRUE), .groups = "drop")
  media_L <- medias$media[medias$Pathotype == "Lymphoid"]
  media_M <- medias$media[medias$Pathotype == "Myeloid"]
  media_F <- medias$media[medias$Pathotype == "Fibroid"]

  # Nombre del tipo celular
  tipo <- mapa_nombres$Celltype[mapa_nombres$col_r == col]
  if (length(tipo) == 0) tipo <- col

  data.frame(
    col_r         = col,
    Celltype      = tipo,
    p_anova       = p_anova,
    p_L_vs_M      = p_LM,
    p_L_vs_F      = p_LF,
    p_M_vs_F      = p_MF,
    media_Lymphoid = ifelse(length(media_L) == 1, media_L, NA),
    media_Myeloid  = ifelse(length(media_M) == 1, media_M, NA),
    media_Fibroid  = ifelse(length(media_F) == 1, media_F, NA),
    stringsAsFactors = FALSE
  )
})

tabla_anova <- do.call(rbind, resultados_anova)
tabla_anova <- tabla_anova %>%
  mutate(
    sig_anova  = ifelse(p_anova < 0.05, "*", "ns"),
    sig_L_vs_M = case_when(p_L_vs_M < 0.001 ~ "***", p_L_vs_M < 0.01 ~ "**",
                            p_L_vs_M < 0.05  ~ "*",   TRUE ~ "ns"),
    sig_L_vs_F = case_when(p_L_vs_F < 0.001 ~ "***", p_L_vs_F < 0.01 ~ "**",
                            p_L_vs_F < 0.05  ~ "*",   TRUE ~ "ns"),
    sig_M_vs_F = case_when(p_M_vs_F < 0.001 ~ "***", p_M_vs_F < 0.01 ~ "**",
                            p_M_vs_F < 0.05  ~ "*",   TRUE ~ "ns")
  ) %>%
  arrange(p_anova)

message("\n--- Tabla de resultados ANOVA (ordenada por p-valor) ---")
print(tabla_anova %>% select(Celltype, p_anova, sig_anova,
                              sig_L_vs_M, sig_L_vs_F, sig_M_vs_F))

write.csv(tabla_anova, "lewis_replication/resultados/tabla_1C_anova.csv", row.names = FALSE)
message("\nGuardado: lewis_replication/resultados/tabla_1C_anova.csv")

# -----------------------------------------------------------------------------
# 4. FUNCIÓN AUXILIAR: BOXPLOT INDIVIDUAL
# -----------------------------------------------------------------------------
# Colores del paper: Lymphoid = azul, Myeloid = rojo, Fibroid = verde
COLORES <- c(
  "Lymphoid" = "#2166AC",   # azul
  "Myeloid"  = "#D6604D",   # rojo
  "Fibroid"  = "#4DAC26"    # verde
)

#' Genera un boxplot de un módulo celular por patotipo con anotaciones de ANOVA
hacer_boxplot <- function(col_r, titulo_corto, stats_fila) {
  df_p <- scores_df %>%
    filter(!is.na(Pathotype)) %>%
    select(Pathotype, score = all_of(col_r))

  # Comparaciones con significancia (solo las significativas; ns se omite)
  comps <- list(
    c("Lymphoid", "Myeloid"),
    c("Lymphoid", "Fibroid"),
    c("Myeloid",  "Fibroid")
  )
  sigs  <- c(stats_fila$sig_L_vs_M, stats_fila$sig_L_vs_F, stats_fila$sig_M_vs_F)
  comps_sig <- comps[sigs != "ns"]
  sigs_sig  <- sigs[sigs != "ns"]

  p <- ggplot(df_p, aes(x = Pathotype, y = score, fill = Pathotype)) +
    geom_boxplot(outlier.size = 1, outlier.alpha = 0.6, width = 0.6) +
    geom_jitter(width = 0.15, size = 0.8, alpha = 0.4) +
    scale_fill_manual(values = COLORES) +
    scale_x_discrete(labels = c(
      "Lymphoid" = "L-M",    # Lympho-myeloid
      "Myeloid"  = "D-M",    # Diffuse-myeloid
      "Fibroid"  = "PI-F"    # Pauci-immune fibroid
    )) +
    labs(title = titulo_corto, x = NULL, y = "Score (eigengene)") +
    theme_bw(base_size = 10) +
    theme(
      legend.position  = "none",
      plot.title       = element_text(size = 9, face = "bold", hjust = 0.5),
      axis.text.x      = element_text(size = 8),
      axis.text.y      = element_text(size = 8),
      panel.grid.minor = element_blank()
    )

  # Añadir anotaciones de significancia (solo cuando hay comparaciones sig.)
  if (length(comps_sig) > 0) {
    p <- p + stat_compare_means(
      comparisons     = comps_sig,
      label           = "p.signif",
      method          = "t.test",    # Bonferroni ya calculado; aquí es solo display
      hide.ns         = TRUE,
      size            = 3,
      tip.length      = 0.01
    )
  }

  # Título general del panel con p del ANOVA
  p_anova_txt <- ifelse(stats_fila$p_anova < 0.001,
    sprintf("ANOVA p=%.2e", stats_fila$p_anova),
    sprintf("ANOVA p=%.3f", stats_fila$p_anova))
  p <- p + labs(subtitle = p_anova_txt)
  p
}

# -----------------------------------------------------------------------------
# 5. SELECCIÓN DE MÓDULOS PARA EL PANEL 1C
# -----------------------------------------------------------------------------
# Prioridad 1: tipos que el paper muestra explícitamente en Fig. 1C
# Prioridad 2: los más significativos en el ANOVA (completar hasta ~8 paneles)

tipo_a_col <- function(patron) {
  mapa_nombres$col_r[grepl(patron, mapa_nombres$Celltype, ignore.case = TRUE)]
}

# Tipos del paper Fig. 1C (sin células plasmáticas que no tenemos)
seleccion_primaria <- c(
  tipo_a_col("^CD19"),          # B cells
  tipo_a_col("^CD4\\+ T"),      # CD4+ T cells genérico
  tipo_a_col("CD14\\+CD16\\+"), # CD14+CD16+ Monocytes
  tipo_a_col("Synoviocyte"),
  tipo_a_col("Mast cell"),
  tipo_a_col("plasmacytoid")    # pDC
)
seleccion_primaria <- seleccion_primaria[!is.na(seleccion_primaria) &
                                         seleccion_primaria != ""]

# Completar con los más significativos si quedan menos de 6
sig_top <- tabla_anova %>%
  filter(!col_r %in% seleccion_primaria) %>%
  slice_min(p_anova, n = max(0, 8 - length(seleccion_primaria)))

cols_panel <- unique(c(seleccion_primaria, sig_top$col_r))
message(sprintf("\nMódulos seleccionados para el panel: %d", length(cols_panel)))
message(paste(" ", mapa_nombres$Celltype[match(cols_panel, mapa_nombres$col_r)], collapse="\n "))

# -----------------------------------------------------------------------------
# 6. GENERAR Y COMPONER BOXPLOTS
# -----------------------------------------------------------------------------
message("\nGenerando boxplots...")

lista_plots <- lapply(cols_panel, function(col) {
  tipo  <- mapa_nombres$Celltype[mapa_nombres$col_r == col]
  if (length(tipo) == 0) tipo <- col

  # Título corto para el panel
  titulo <- gsub("CD4\\+CD25-CD45RA-", "CD4+CD45RA- mem", tipo)
  titulo <- gsub("CD4\\+CD25\\+CD45RA\\+", "Treg naive", titulo)
  titulo <- gsub("CD4\\+CD25\\+CD45RA-", "Treg mem", titulo)
  titulo <- gsub("Dendritic Cells - plasmacytoid", "pDC", titulo)
  titulo <- gsub("Endothelial Cells -", "Endot.", titulo)
  titulo <- gsub("gamma delta positive", "γδ", titulo)
  titulo <- gsub("Natural Killer Cells", "NK", titulo)

  stats_fila <- tabla_anova[tabla_anova$col_r == col, ]
  hacer_boxplot(col, titulo, stats_fila)
})

# Composición con patchwork: 3 columnas
n_cols <- 3
n_rows <- ceiling(length(lista_plots) / n_cols)

panel_1C <- wrap_plots(lista_plots, ncol = n_cols) +
  plot_annotation(
    title    = "Figura 1C — Réplica: Scores de módulos celulares por patotipo",
    subtitle = "ANOVA de una vía con post-hoc Bonferroni | L-M = Lympho-myeloid, D-M = Diffuse-myeloid, PI-F = Pauci-immune Fibroid",
    caption  = "Células plasmáticas excluidas (firma no disponible en Table S4)\nEtiquetas de significancia: * p<0.05, ** p<0.01, *** p<0.001",
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9),
      plot.caption  = element_text(size = 8, color = "gray40")
    )
  )

# -----------------------------------------------------------------------------
# 7. GUARDAR FIGURA
# -----------------------------------------------------------------------------
alto_por_fila <- 3.5
ancho_total   <- n_cols * 3.5

ggsave("lewis_replication/resultados/panel_1C.pdf",
       plot   = panel_1C,
       width  = ancho_total,
       height = n_rows * alto_por_fila + 1,
       units  = "in")
message(sprintf("Guardado: resultados/panel_1C.pdf  (%d columnas x %d filas de boxplots)",
  n_cols, n_rows))

ggsave("lewis_replication/resultados/panel_1C.png",
       plot   = panel_1C,
       width  = ancho_total,
       height = n_rows * alto_por_fila + 1,
       units  = "in",
       dpi    = 300)
message("Guardado: resultados/panel_1C.png")

# -----------------------------------------------------------------------------
# 8. RESUMEN DE RESULTADOS ESPERADOS
# -----------------------------------------------------------------------------
message("\n--- Verificación contra resultados del paper (Figura 1C) ---")
check_pares <- list(
  list(tipo = "CD19+ B Cells", dir = "Lymphoid > Myeloid y Fibroid"),
  list(tipo = "CD14+CD16+ Monocytes", dir = "Myeloid > Fibroid"),
  list(tipo = "Synoviocyte", dir = "Fibroid > Lymphoid y Myeloid")
)

for (ch in check_pares) {
  col_r <- tipo_a_col(sub("^(CD\\d+[^\\s]*).+$", "\\1", ch$tipo))
  if (length(col_r) > 0 && col_r[1] %in% tabla_anova$col_r) {
    fila <- tabla_anova[tabla_anova$col_r == col_r[1], ]
    message(sprintf("  %-25s | p_anova=%.4f | esperado: %s",
      ch$tipo, fila$p_anova, ch$dir))
  }
}

message("\n=== Panel 1C completado. Continúa con 04_panel_1E.R ===")

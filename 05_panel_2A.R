# =============================================================================
# 05_panel_2A.R
# Etapa 6: Panel 2A — Correlaciones de Spearman entre módulos celulares
#                      y variables clínicas basales, con ajuste FDR (BH)
#
# Réplica de: Lewis et al. 2019, Cell Reports 28:2455–2470, Figura 2A
#
# LIMITACIONES DECLARADAS (frente al paper original):
#   - Ecografía (ST/PD en articulación biopsiada y 12 articulaciones) y
#     Sharp-van der Heijde NO tienen datos individuales públicos → se omiten.
#   - Células plasmáticas excluidas (firma ausente en Table S4).
#   - Se usan las muestras con patotipo asignado (sin "Ungraded"), porque así
#     quedaron en 01_carga_datos.R

# =============================================================================
# Instrucciones:
#   1. Ejecuta antes 01_carga_datos.R y 02_puntuaciones_svd.R.
#   2. Session > Set Working Directory > To Source File Location.
#   3. Paquetes: install.packages(c("dplyr", "tidyr", "readr"))
#      (el gráfico usa gráficos base de R; no necesita ggplot2)
#   4. Ejecuta el script completo. Salidas en resultados/:
#        panel_2A.pdf / panel_2A.png
#        tabla_2A_spearman.csv  (rho, p, p ajustado FDR, n por par)
# =============================================================================

library(dplyr)
library(tidyr)
library(readr)

dir.create("resultados", showWarnings = FALSE)
message("=== Panel 2A: Spearman módulos vs variables clínicas ===\n")

# -----------------------------------------------------------------------------
# 1. CARGAR DATOS
# -----------------------------------------------------------------------------
if (!file.exists("lewis_replication/datos/puntuaciones_svd.RData")) {
  stop("No se encontró datos/puntuaciones_svd.RData. Ejecuta 02_puntuaciones_svd.R.")
}
load("lewis_replication/datos/puntuaciones_svd.RData")   # scores_df, mapa_nombres, meta_ok, resumen_cob

stopifnot("scores_df y meta_ok no están alineados" =
            all(scores_df$sample == meta_ok$sample))

cols_score <- setdiff(colnames(scores_df), c("sample", "Pathotype"))
# Quitar módulos sin score (todo NA)
cols_score <- cols_score[colSums(!is.na(scores_df[, cols_score, drop = FALSE])) > 0]
message(sprintf("Módulos: %d | Muestras: %d", length(cols_score), nrow(scores_df)))

# -----------------------------------------------------------------------------
# 2. IDENTIFICAR VARIABLES CLÍNICAS EN meta_ok
# -----------------------------------------------------------------------------
# Las columnas vienen del SDRF con nombres tipo "Characteristics[ESR]".
# Se buscan por patrón y se les asigna una etiqueta corta como en el paper.
# Si alguna no aparece, se informa y se omite.
message("\nColumnas disponibles en meta_ok:")
message(paste(" ", colnames(meta_ok), collapse = "\n"))

patrones_clin <- c(
  "ESR"            = "\\bESR\\b|erythrocyte.sedimentation",
  "CRP"            = "\\bCRP\\b|C.reactive",
  "CCP"            = "\\bCCP\\b|citrullinated",
  "RF"             = "\\bRF\\b|rheumatoid.factor",
  "VAS"            = "\\bVAS\\b|visual.analog",
  "HAQ"            = "\\bHAQ\\b|health.assessment",
  "DAS28"          = "DAS28",
  "Tender joints"  = "tender",
  "Swollen joints" = "swollen"
)

# Excluir columnas de histología/patotipo que podrían coincidir por accidente
excluir <- "^sample$|Pathotype|pathotype|histolog|inflammatory|^CD\\d"

vars_clin <- list()
for (etq in names(patrones_clin)) {
  hits <- grep(patrones_clin[[etq]], colnames(meta_ok), ignore.case = TRUE, value = TRUE)
  hits <- hits[!grepl(excluir, hits)]
  if (length(hits) == 0) {
    message(sprintf("  [omitida] %-15s — no se encontró columna", etq))
    next
  }
  if (length(hits) > 1) {
    message(sprintf("  [aviso]   %-15s — varias columnas (%s); se usa la primera",
                    etq, paste(hits, collapse = ", ")))
  }
  x <- suppressWarnings(as.numeric(as.character(meta_ok[[hits[1]]])))
  n_ok <- sum(!is.na(x))
  if (n_ok < 10) {
    message(sprintf("  [omitida] %-15s — solo %d valores numéricos en '%s'", etq, n_ok, hits[1]))
    next
  }
  vars_clin[[etq]] <- x
  message(sprintf("  [OK]      %-15s ← '%s' (n = %d)", etq, hits[1], n_ok))
}

if (length(vars_clin) == 0) {
  stop("No se encontró ninguna variable clínica numérica. Revisa los nombres impresos arriba.")
}
clin_df <- as.data.frame(vars_clin, check.names = FALSE)

# -----------------------------------------------------------------------------
# 3. CORRELACIONES DE SPEARMAN
# -----------------------------------------------------------------------------
# cor.test con exact = FALSE para evitar advertencias por empates.
message("\nCalculando correlaciones de Spearman...")

res <- expand.grid(modulo = cols_score, variable = names(clin_df),
                   stringsAsFactors = FALSE)
res$rho <- NA_real_; res$p <- NA_real_; res$n <- NA_integer_

for (i in seq_len(nrow(res))) {
  x <- scores_df[[res$modulo[i]]]
  y <- clin_df[[res$variable[i]]]
  ok <- complete.cases(x, y)
  res$n[i] <- sum(ok)
  if (sum(ok) < 10) next
  ct <- cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
  res$rho[i] <- unname(ct$estimate)
  res$p[i]   <- ct$p.value
}

# Ajuste FDR de Benjamini-Hochberg sobre todos los tests a la vez
res$p_fdr <- p.adjust(res$p, method = "BH")
res$sig <- case_when(
  res$p_fdr < 0.001 ~ "***",
  res$p_fdr < 0.01  ~ "**",
  res$p_fdr < 0.05  ~ "*",
  TRUE              ~ ""
)

# Etiqueta legible del módulo
res$Celltype <- mapa_nombres$Celltype[match(res$modulo, mapa_nombres$col_r)]
res$Celltype[is.na(res$Celltype)] <- res$modulo[is.na(res$Celltype)]

write_csv(res %>% select(Celltype, variable, n, rho, p, p_fdr, sig) %>%
            arrange(p_fdr),
          "lewis_replication/resultados/tabla_2A_spearman.csv")
message("Guardado: lewis_replication/resultados/tabla_2A_spearman.csv")

# -----------------------------------------------------------------------------
# 4. ORDEN DE FILAS POR CLUSTERING (para un heatmap legible)
# -----------------------------------------------------------------------------
rho_mat <- res %>%
  select(Celltype, variable, rho) %>%
  pivot_wider(names_from = variable, values_from = rho) %>%
  as.data.frame()
rownames(rho_mat) <- rho_mat$Celltype
rho_mat$Celltype <- NULL
rho_m <- as.matrix(rho_mat)
rho_m[is.na(rho_m)] <- 0   # solo para ordenar; no afecta a los valores mostrados

orden_filas <- if (nrow(rho_m) > 2) {
  rownames(rho_m)[hclust(dist(rho_m), method = "ward.D2")$order]
} else rownames(rho_m)

res$Celltype <- factor(res$Celltype, levels = rev(orden_filas))
res$variable <- factor(res$variable, levels = names(clin_df))

# -----------------------------------------------------------------------------
# 5. HEATMAP DE CORRELACIONES
# -----------------------------------------------------------------------------
# Se dibuja con gráficos base de R (sin ggplot2) para evitar el error
# "no applicable method for `@`" de ggplot2 4.x / S7 en algunas instalaciones.
lim <- max(0.6, ceiling(max(abs(res$rho), na.rm = TRUE) * 10) / 10)

vars_x <- names(clin_df)
nr <- length(orden_filas); nc <- length(vars_x)
M <- matrix(NA_real_, nr, nc, dimnames = list(orden_filas, vars_x))
S <- matrix("",       nr, nc, dimnames = list(orden_filas, vars_x))
for (k in seq_len(nrow(res))) {
  fi <- as.character(res$Celltype[k]); co <- as.character(res$variable[k])
  M[fi, co] <- res$rho[k]
  S[fi, co] <- res$sig[k]
}

paleta <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
color_de <- function(r) {
  if (is.na(r)) return("grey85")
  paleta[round((max(min(r, lim), -lim) + lim) / (2 * lim) * 100) + 1]
}

dibujar_2A <- function() {
  op <- par(mar = c(5, 17, 8, 7), xpd = NA)
  on.exit(par(op))
  plot.new()
  plot.window(xlim = c(0, nc), ylim = c(0, nr), xaxs = "i", yaxs = "i")
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    y0 <- nr - i
    rect(j - 1, y0, j, y0 + 1, col = color_de(M[i, j]), border = "white")
    if (S[i, j] != "") text(j - 0.5, y0 + 0.4, S[i, j], cex = 0.8)
  }
  # Etiquetas de filas (izquierda) y columnas (arriba, giradas)
  text(-0.1, nr - seq_len(nr) + 0.5, orden_filas, adj = 1, cex = 0.7)
  text(seq_len(nc) - 0.5, nr + 0.15, vars_x, srt = 45, adj = c(0, 0), cex = 0.8)
  # Barra de color (derecha)
  vals <- seq(-lim, lim, length.out = 51)
  h <- nr * 0.5 / 51
  for (k in seq_along(vals)) {
    rect(nc + 0.4, k * h, nc + 0.8, (k + 1) * h, col = color_de(vals[k]), border = NA)
  }
  text(nc + 0.9, c(1, 26, 51) * h + h / 2, sprintf("%.1f", c(-lim, 0, lim)), adj = 0, cex = 0.7)
  text(nc + 0.4, 52.5 * h, "Spearman rho", adj = 0, cex = 0.75)
  # Títulos y notas
  mtext("Figura 2A - Réplica: módulos celulares vs variables clínicas basales",
        side = 3, line = 6, adj = 0, font = 2, cex = 1)
  mtext(sprintf("Spearman; FDR (Benjamini-Hochberg) sobre %d tests | n = %d muestras",
                sum(!is.na(res$p)), nrow(scores_df)),
        side = 3, line = 5, adj = 0, cex = 0.75)
  mtext(paste("* FDR<0.05, ** FDR<0.01, *** FDR<0.001.",
              "Omitidos (sin datos individuales públicos): ecografía y Sharp-van der Heijde.",
              "Células plasmáticas excluidas (no están en Table S4).", sep = "\n"),
        side = 1, line = 3.8, adj = 0, cex = 0.6, col = "grey40")
}

alto  <- 3 + 0.28 * nr
ancho <- 5 + 0.6 * nc
pdf("lewis_replication/resultados/panel_2A.pdf", width = ancho, height = alto)
dibujar_2A()
dev.off()
png("lewis_replication/resultados/panel_2A.png", width = ancho, height = alto, units = "in", res = 300)
dibujar_2A()
dev.off()
message("Guardado: lewis_replication/resultados/panel_2A.pdf y resultados/panel_2A.png")

# -----------------------------------------------------------------------------
# 6. COMPARACIÓN CON EL PAPER
# -----------------------------------------------------------------------------
# En el texto del paper: varios módulos (incluidos monocitos/macrófagos)
# correlacionan con DAS28-ESR; pDC con ESR (padj = 0.0099); la firma de
# células plasmáticas con CCP y RF (no replicable aquí).
message("\n--- Correlaciones significativas (FDR < 0.05) ---")
sig_tab <- res %>% filter(p_fdr < 0.05) %>% arrange(p_fdr) %>%
  select(Celltype, variable, n, rho, p_fdr)
if (nrow(sig_tab) == 0) {
  message("  Ninguna correlación alcanza FDR < 0.05.")
} else {
  print(as.data.frame(sig_tab), row.names = FALSE, digits = 3)
}

message("\nReferencia del paper para comparar: pDC vs ESR (padj = 0.0099);")
message("monocitos/macrófagos vs DAS28-ESR (positivas).")
# =============================================================================
# 01_carga_datos.R
# Réplica de Lewis et al. 2019 — Cell Reports 28:2455-2470
# Dataset: ArrayExpress E-MTAB-6141
# =============================================================================
# Instrucciones:
#   1. Abre RStudio y establece este directorio como directorio de trabajo:
#      Session > Set Working Directory > To Source File Location
#   2. Instala los paquetes de la línea siguiente si no los tienes:
#      install.packages(c("readr", "readxl", "dplyr", "stringr"))
#   3. Ejecuta el script completo (Ctrl+Shift+Enter)
#   4. Revisa los mensajes en la consola. Si alguna columna no se encuentra,
#      el script indica qué columnas están disponibles para que las ajustes.
# =============================================================================

library(readr)
library(readxl)
library(dplyr)
library(stringr)

dir.create("datos", showWarnings = FALSE)
message("=== ETAPA 2: Carga de datos ===\n")

# -----------------------------------------------------------------------------
# 1. DESCARGAR ARCHIVOS
# -----------------------------------------------------------------------------
message("--- 1. Descarga de archivos ---")

# 1a. Matriz de expresión (log2-normalizada, 87 muestras sinoviales)
mat_url  <- "https://raw.githubusercontent.com/kevinblighe/E-MTAB-6141/master/rdata/mat.tsv"
mat_path <- "lewis_replication/datos/mat.tsv"
if (!file.exists(mat_path)) {
  message("Descargando matriz de expresión (~28 MB)...")
  download.file(mat_url, destfile = mat_path, mode = "wb")
  message("  OK: lewis_replication/datos/mat.tsv")
} else {
  message("  Ya existe lewis_replication/datos/mat.tsv — omitiendo descarga.")
}

# 1b. Metadatos de GitHub (sample, Pathotype, scores de histología)
meta_url  <- "https://raw.githubusercontent.com/kevinblighe/E-MTAB-6141/master/rdata/metadata.tsv"
meta_path <- "lewis_replication/datos/metadata.tsv"
if (!file.exists(meta_path)) {
  message("Descargando metadata.tsv...")
  download.file(meta_url, destfile = meta_path, mode = "wb")
  message("  OK: lewis_replication/datos/metadata.tsv")
} else {
  message("  Ya existe lewis_replication/datos/metadata.tsv — omitiendo descarga.")
}

# 1c. SDRF de E-MTAB-6141 (variables clínicas individuales)
sdrf_url  <- "https://www.ebi.ac.uk/biostudies/files/E-MTAB-6141/E-MTAB-6141.sdrf.txt"
sdrf_path <- "lewis_replication/datos/sdrf.txt"
if (!file.exists(sdrf_path)) {
  message("Descargando SDRF de E-MTAB-6141...")
  download.file(sdrf_url, destfile = sdrf_path, mode = "wb")
  message("  OK: lewis_replication/datos/sdrf.txt")
} else {
  message("  Ya existe lewis_replication/datos/sdrf.txt — omitiendo descarga.")
}

# 1d. Tablas suplementarias (zip de Europe PMC) → extraer mmc2.xlsx (Table S4)
zip_path  <- "lewis_replication/datos/supp.zip"
mmc2_path <- "lewis_replication/datos/mmc2.xlsx"
if (!file.exists(mmc2_path)) {
  if (!file.exists(zip_path)) {
    message("Descargando tablas suplementarias (~28 MB)...")
    download.file(
      "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6718830/supplementaryFiles",
      destfile = zip_path, mode = "wb"
    )
    message("  OK: lewis_replication/datos/supp.zip")
  }
  message("Extrayendo mmc2.xlsx del zip...")
  archivos_zip <- unzip(zip_path, list = TRUE)
  cat("  Contenido del zip:\n"); print(archivos_zip[, c("Name","Length")])
  
  # Intentar extraer mmc2.xlsx directamente
  mmc2_en_zip <- archivos_zip$Name[grepl("mmc2\\.xlsx$", archivos_zip$Name)]
  if (length(mmc2_en_zip) == 1) {
    unzip(zip_path, files = mmc2_en_zip, exdir = "datos", junkpaths = TRUE)
    message("  OK: lewis_replication/datos/mmc2.xlsx extraído")
  } else {
    stop(paste(
      "No se encontró mmc2.xlsx en el zip. Archivos disponibles:",
      paste(archivos_zip$Name, collapse = ", "),
      "\nExtrae mmc2.xlsx manualmente y guárdalo en lewis_replication/datos/mmc2.xlsx"
    ))
  }
} else {
  message("  Ya existe lewis_replication/datos/mmc2.xlsx — omitiendo extracción.")
}

# -----------------------------------------------------------------------------
# 2. CARGAR MATRIZ DE EXPRESIÓN
# -----------------------------------------------------------------------------
message("\n--- 2. Matriz de expresión ---")
mat_raw <- read_tsv(mat_path, show_col_types = FALSE)

# Primera columna = símbolo de gen
gene_col  <- colnames(mat_raw)[1]
gene_syms <- mat_raw[[gene_col]]
mat       <- as.matrix(mat_raw[, -1])
rownames(mat) <- gene_syms

message(sprintf("  Dimensiones: %d genes x %d muestras", nrow(mat), ncol(mat)))
message(sprintf("  Rango de valores (log2): [%.2f, %.2f]", min(mat), max(mat)))
message(sprintf("  Primeras muestras: %s", paste(head(colnames(mat), 4), collapse = ", ")))

# -----------------------------------------------------------------------------
# 3. CARGAR METADATOS DE GITHUB
# -----------------------------------------------------------------------------
message("\n--- 3. Metadatos de GitHub ---")
meta_gh <- read_tsv(meta_path, show_col_types = FALSE)

message(sprintf("  %d muestras, columnas: %s",
  nrow(meta_gh), paste(colnames(meta_gh), collapse = ", ")))
message("  Distribución de patotipos:")
print(table(meta_gh$Pathotype, useNA = "always"))

# -----------------------------------------------------------------------------
# 4. CARGAR SDRF Y EXTRAER VARIABLES CLÍNICAS
# -----------------------------------------------------------------------------
message("\n--- 4. SDRF de E-MTAB-6141 ---")
sdrf <- read_tsv(sdrf_path, show_col_types = FALSE)
message(sprintf("  %d filas totales (sinovio + sangre), %d columnas", nrow(sdrf), ncol(sdrf)))
message("  Todas las columnas del SDRF:")
cat(paste(" ", seq_along(colnames(sdrf)), colnames(sdrf), sep = " ", collapse = "\n"), "\n")

# --- 4a. Identificar columna de tejido y filtrar sinovio ---
# Buscar columna con "organism part" o "tissue"
col_tejido <- colnames(sdrf)[
  str_detect(colnames(sdrf), regex("organism.part|tissue.type", ignore_case = TRUE))
]
if (length(col_tejido) == 0) {
  stop(paste(
    "No se encontró columna de tejido ('organism part' o 'tissue type').",
    "Revisa la lista de columnas impresa arriba y ajusta esta línea."
  ))
}
message(sprintf("  Columna de tejido: '%s'", col_tejido[1]))
message("  Valores únicos en esa columna:")
print(table(sdrf[[col_tejido[1]]], useNA = "always"))

# Filtrar sinovio (ajustar el patrón si el valor exacto difiere)
sdrf_sin <- sdrf %>%
  filter(str_detect(.data[[col_tejido[1]]], regex("synov", ignore_case = TRUE)))
message(sprintf("  Muestras sinoviales: %d", nrow(sdrf_sin)))

# --- 4b. Identificar columna de SAM ID ---
# Esperado: "Comment[GenentechID]"
# Importante: no buscar "SAM" en el nombre, porque coincide con
# "Comment[ENA_SAMPLE]" (IDs ERS...) y el join falla en silencio.
col_sam <- colnames(sdrf_sin)[
  str_detect(colnames(sdrf_sin), regex("GenentechID", ignore_case = TRUE))
]
if (length(col_sam) == 0) {
  # Fallback: columna cuyo contenido tiene IDs tipo SAM9103xxx
  col_sam <- colnames(sdrf_sin)[
    sapply(sdrf_sin, function(x) any(str_detect(as.character(x), "^SAM\\d+$"), na.rm = TRUE))
  ]
}
if (length(col_sam) == 0) {
  stop(paste(
    "No se encontró columna de SAM ID.",
    "Revisa la lista de columnas e identifica cuál contiene los IDs SAM9103xxx.",
    "Luego reemplaza col_sam <- 'nombre_de_columna' justo aquí."
  ))
}
message(sprintf("  Columna de SAM ID: '%s'", col_sam[1]))
message(sprintf("  Ejemplos de IDs: %s",
  paste(head(sdrf_sin[[col_sam[1]]], 4), collapse = ", ")))

# Renombrar a 'sample' para facilitar el join
sdrf_sin <- sdrf_sin %>% rename(sample = all_of(col_sam[1]))

# El SDRF repite cada muestra en varias filas (una por archivo de lecturas).
# Dejar una fila por muestra para no duplicar muestras en el join.
n_antes  <- nrow(sdrf_sin)
sdrf_sin <- sdrf_sin %>% distinct(sample, .keep_all = TRUE)
message(sprintf("  Filas sinoviales: %d -> %d muestras únicas", n_antes, nrow(sdrf_sin)))

# --- 4c. Seleccionar variables clínicas para Panel 2A ---
# Buscar columnas que contengan las variables de interés
buscar_col <- function(patron) {
  colnames(sdrf_sin)[str_detect(colnames(sdrf_sin), regex(patron, ignore_case = TRUE))]
}

vars_encontradas <- c(
  "sample",
  buscar_col("\\bESR\\b|erythrocyte.sedimentation"),
  buscar_col("\\bCRP\\b|C.reactive"),
  buscar_col("\\bCCP\\b|citrullinated"),
  buscar_col("\\bRF\\b|rheumatoid.factor"),
  buscar_col("\\bVAS\\b|visual.analog"),
  buscar_col("\\bHAQ\\b|health.assessment"),
  buscar_col("DAS28"),
  buscar_col("TENDER|TJC"),
  buscar_col("SWOLLEN|SJC"),
  buscar_col("inflammatory.score"),
  buscar_col("pathotype|synovial.type|histolog")
)
vars_encontradas <- unique(vars_encontradas)
message(sprintf("  Variables clínicas identificadas (%d): %s",
  length(vars_encontradas), paste(vars_encontradas, collapse = ", ")))

sdrf_clin <- sdrf_sin %>% select(all_of(vars_encontradas))

# -----------------------------------------------------------------------------
# 5. UNIR METADATA Y CONVERTIR VARIABLES CLÍNICAS A NUMÉRICO
# -----------------------------------------------------------------------------
message("\n--- 5. Combinación de metadatos ---")

meta_full <- meta_gh %>%
  left_join(sdrf_clin, by = "sample")

message(sprintf("  Muestras en meta_gh:  %d", nrow(meta_gh)))
message(sprintf("  Muestras en sdrf_sin: %d", nrow(sdrf_sin)))
n_match <- sum(meta_gh$sample %in% sdrf_sin$sample)
message(sprintf("  Muestras combinadas:  %d | con datos del SDRF: %d",
  nrow(meta_full), n_match))
if (n_match == 0) {
  stop("Ninguna muestra coincide entre metadata.tsv y el SDRF. Revisa la columna de SAM ID.")
}
stopifnot("El join duplicó muestras" = !any(duplicated(meta_full$sample)))

# Convertir variables clínicas a numérico
# (el SDRF puede codificarlas como carácter)
vars_clin_num <- setdiff(vars_encontradas, c("sample", buscar_col("pathotype|synovial.type|histolog")))
for (v in vars_clin_num) {
  if (v %in% colnames(meta_full)) {
    meta_full[[v]] <- suppressWarnings(as.numeric(meta_full[[v]]))
  }
}

# -----------------------------------------------------------------------------
# 6. ALINEAR MATRIZ Y METADATOS
# -----------------------------------------------------------------------------
message("\n--- 6. Alineación matriz-metadatos ---")

muestras_ok <- intersect(meta_full$sample, colnames(mat))
message(sprintf("  En metadatos: %d | En matriz: %d | En ambos: %d",
  nrow(meta_full), ncol(mat), length(muestras_ok)))

if (length(muestras_ok) < 50) {
  warning(sprintf(
    "Solo %d muestras comunes. Verifica que los SAM IDs coincidan. ",
    length(muestras_ok)
  ))
  message("  Ejemplos de IDs en metadata: ", paste(head(meta_full$sample, 3), collapse=", "))
  message("  Ejemplos de IDs en matriz:   ", paste(head(colnames(mat), 3), collapse=", "))
}

mat_sin  <- mat[, muestras_ok]
meta_sin <- meta_full %>%
  filter(sample %in% muestras_ok) %>%
  arrange(match(sample, muestras_ok))

stopifnot("El orden de muestras no coincide entre matriz y metadatos" =
  all(colnames(mat_sin) == meta_sin$sample))
message("  Verificación de orden: OK")

# -----------------------------------------------------------------------------
# 7. EXCLUIR PATOTIPO 'UNGRADED' Y DEFINIR NIVELES
# -----------------------------------------------------------------------------
message("\n--- 7. Filtros finales ---")

# Buscar columna de patotipo (puede venir de meta_gh o del SDRF)
col_pathotype <- "Pathotype"  # de meta_gh; ajustar si el SDRF tiene otra
if (!col_pathotype %in% colnames(meta_sin)) {
  stop("No se encontró columna 'Pathotype'. Revisa el nombre en meta_full.")
}

meta_sin <- meta_sin %>%
  mutate(!!col_pathotype := factor(.data[[col_pathotype]],
    levels = c("Lymphoid", "Myeloid", "Fibroid")))
# NA = "Ungraded" → quedan excluidos de los análisis paramétricos

excl <- is.na(meta_sin$Pathotype)
message(sprintf("  Muestras Ungraded excluidas: %d", sum(excl)))
message(sprintf("  Muestras para análisis: %d", sum(!excl)))
print(table(meta_sin$Pathotype, useNA = "always"))

mat_ok  <- mat_sin[, !excl]
meta_ok <- meta_sin[!excl, ]

stopifnot(all(colnames(mat_ok) == meta_ok$sample))

# -----------------------------------------------------------------------------
# 8. CARGAR FIRMAS FANTOM5 (TABLE S4)
# -----------------------------------------------------------------------------
message("\n--- 8. Firmas FANTOM5 (Table S4 = mmc2.xlsx) ---")

firmas_raw <- read_excel(mmc2_path, sheet = 1)
message(sprintf("  %d genes, %d tipos celulares",
  nrow(firmas_raw), length(unique(firmas_raw$Celltype))))
message("  Columnas: ", paste(colnames(firmas_raw), collapse = ", "))
message("  Genes por tipo celular:")
print(firmas_raw %>% count(Celltype, name = "n_genes") %>% arrange(desc(n_genes)))

# -----------------------------------------------------------------------------
# 9. GUARDAR
# -----------------------------------------------------------------------------
message("\n--- 9. Guardando datos_preprocesados.RData ---")
save(mat_ok, meta_ok, firmas_raw,
     file = "lewis_replication/datos/datos_preprocesados.RData")
message("  Guardado OK")
message(sprintf("  mat_ok:    %d genes x %d muestras", nrow(mat_ok), ncol(mat_ok)))
message(sprintf("  meta_ok:   %d muestras x %d variables", nrow(meta_ok), ncol(meta_ok)))
message(sprintf("  firmas_raw: %d filas (Table S4)", nrow(firmas_raw)))
message("\n=== Etapa 2 completada. Continúa con 02_puntuaciones_svd.R ===")

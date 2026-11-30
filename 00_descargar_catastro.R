# =====================================================================
# 00_descargar_catastro.R
# Descarga las parcelas catastrales (servicio INSPIRE de la Dirección
# General del Catastro) que cubren la zona de estudio, para usarlas como
# "rodales" en el script 03.
#
# Usa el paquete CatastRo y el servicio WFS por bloques. El servicio
# solo admite peticiones de 1 km2 como máximo, así que la zona se divide
# en bloques y luego se unen los resultados.
# No funciona en País Vasco ni Navarra (tienen catastro propio).
# =====================================================================

cfg <- list(
  aoi        = "datos/aoi/Parcela_bosque.shp",
  epsg       = 25830,
  # m. El servicio limita a 1 km2 por petición, pero lo mide en Web Mercator,
  # que a 43º de latitud infla el área ~1,9 veces: 650 m -> 0,42 km2 reales ~ 0,8 "km2"
  tam_bloque = 650,
  salida     = "datos/rodales/parcelas_catastro.gpkg",
  recortar   = FALSE          # TRUE: recorta las parcelas al límite de la zona
)

# Si se ejecuta desde ejecutar.R, la configuración de la zona sustituye a la de arriba
if (exists("aplicar_config")) cfg <- aplicar_config(cfg, "s00")

pkgs  <- c("CatastRo", "sf")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) install.packages(faltan)
suppressPackageStartupMessages({ library(CatastRo); library(sf) })

aoi <- st_read(cfg$aoi, quiet = TRUE)
if (is.na(st_crs(aoi))) aoi <- st_set_crs(aoi, cfg$epsg)
aoi   <- st_transform(aoi, cfg$epsg)
aoi_u <- st_union(st_geometry(aoi))
bb    <- st_bbox(aoi_u)

# Rejilla de bloques que tocan la zona de estudio
xs <- seq(floor(bb["xmin"]), ceiling(bb["xmax"]), by = cfg$tam_bloque)
ys <- seq(floor(bb["ymin"]), ceiling(bb["ymax"]), by = cfg$tam_bloque)
bloques <- expand.grid(x0 = xs, y0 = ys)
celdas  <- lapply(seq_len(nrow(bloques)), function(i) {
  x0 <- bloques$x0[i]; y0 <- bloques$y0[i]
  st_polygon(list(rbind(c(x0, y0), c(x0 + cfg$tam_bloque, y0),
                        c(x0 + cfg$tam_bloque, y0 + cfg$tam_bloque),
                        c(x0, y0 + cfg$tam_bloque), c(x0, y0))))
})
celdas <- st_sfc(celdas, crs = cfg$epsg)
usar   <- which(lengths(st_intersects(celdas, aoi_u)) > 0)
cat("Bloques a descargar:", length(usar), "\n")

trozos <- list()
for (k in seq_along(usar)) {
  i  <- usar[k]
  x0 <- bloques$x0[i]; y0 <- bloques$y0[i]
  caja <- c(x0, y0, x0 + cfg$tam_bloque, y0 + cfg$tam_bloque)
  res <- NULL; motivo <- "el servicio devolvió un resultado vacío"
  for (intento in 1:3) {                       # reintenta si el servicio falla
    res <- tryCatch(catr_wfs_get_parcels_bbox(caja, srs = cfg$epsg, verbose = FALSE),
                    error = function(e) { motivo <<- conditionMessage(e); NULL })
    if (!is.null(res) && nrow(res)) break
    res <- NULL
    Sys.sleep(3)
  }
  if (is.null(res)) {
    cat(sprintf("  bloque %d/%d: SIN RESPUESTA -> %s\n", k, length(usar), motivo))
  } else {
    if (nrow(res) >= 5000) cat("  AVISO: bloque con 5000 parcelas (límite del servicio), pueden faltar\n")
    trozos[[length(trozos) + 1]] <- res
    cat(sprintf("  bloque %d/%d: %d parcelas\n", k, length(usar), nrow(res)))
  }
  Sys.sleep(1)                                  # no saturar el servicio
}
if (!length(trozos)) stop("No se ha descargado nada. Revisa la conexión a internet.")

# Unir, quitar duplicados (parcelas que cruzan varios bloques) y quedarse
# con las que tocan la zona de estudio
cols   <- Reduce(intersect, lapply(trozos, names))
parc   <- do.call(rbind, lapply(trozos, function(t) t[, cols]))
parc   <- st_transform(parc, cfg$epsg)
id_col <- if ("localId" %in% names(parc)) "localId" else names(parc)[1]
parc   <- parc[!duplicated(parc[[id_col]]), ]
parc   <- st_make_valid(parc)
parc   <- parc[lengths(st_intersects(parc, aoi_u)) > 0, ]
if (cfg$recortar) parc <- suppressWarnings(st_intersection(parc, aoi_u))

parc$area_ha <- round(as.numeric(st_area(parc)) / 1e4, 3)
dir.create(dirname(cfg$salida), recursive = TRUE, showWarnings = FALSE)
st_write(parc, cfg$salida, delete_dsn = TRUE, quiet = TRUE)
st_write(parc, sub("\\.gpkg$", ".shp", cfg$salida), delete_dsn = TRUE, quiet = TRUE)

cat("\nParcelas en la zona de estudio:", nrow(parc), "\n")
cat("Superficie: mediana", round(median(parc$area_ha), 2), "ha | máxima", round(max(parc$area_ha), 1), "ha\n")
cat("Campo identificador (referencia catastral):", id_col, "\n")
cat("Guardado en:", normalizePath(cfg$salida), "\n")

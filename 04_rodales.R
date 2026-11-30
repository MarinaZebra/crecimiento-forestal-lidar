# =====================================================================
# 04_rodales.R
# Rodales automáticos a partir del LiDAR y crecimiento por rodal.
#
# Idea: dividir la zona en manchas homogéneas (como haría un técnico al
# estratificar un monte) usando solo datos que generan los scripts 02 y 03:
#   - tipo de masa en celdas de 20 m: corta / sin arbolado / regenerado o
#     plantación nueva / arbolado por clases de altura dominante
#   - (opcional) límites de propiedad: parcelas catastrales, descartando
#     las lineales (caminos, arroyos)
# Las manchas pequeñas se funden con la vecina (filtro "sieve").
#
# Resultado principal por rodal: crecimiento de la ALTURA DOMINANTE, media de
# las celdas de 10 m "continuo" del script 03 (enfoque por masa, sin árboles),
# con su intervalo de confianza.
#
# Necesita las salidas de 02_preparacion.R y 03_altura_dominante.R.
# =====================================================================

# ---- 0. Configuración (EDITA AQUÍ) ----------------------------------
cfg <- list(
  dir_prep    = "salidas/02_preparacion",
  dir_masa    = "salidas/03_masa",
  aoi         = "datos/aoi/Parcela_bosque.shp",
  epsg        = 25830,
  dir_salida  = "salidas/04_rodales",

  # Límites de propiedad (opcional). NULL = solo criterios LiDAR.
  parcelas       = "datos/rodales/parcelas_catastro.gpkg",
  campo_parcela  = "localId",
  ancho_lineal   = 15,     # m: parcelas más estrechas que esto (caminos, arroyos) se ignoran

  res          = 20,       # m, celda para delimitar rodales
  sup_minima   = 0.5,      # ha, superficie mínima de rodal
  cortes_h     = c(15, 25),# m, límites de las clases de altura dominante
  h_arbolado   = 5,        # m, por debajo no se considera arbolado
  frac_nuevo   = 0.5,      # fracción de celdas 'nuevo arbolado' para tipo "regenerado"
  frac_corta   = 0.5,      # fracción de celdas 'corta' para tipo "corta reciente"
  min_celdas   = 10,       # celdas 'continuo' mínimas (0,1 ha) para dar crecimiento
  ic_abs       = 0.05,     # m/año: el IC95 es aceptable si su semiamplitud es <= este valor
  ic_rel       = 0.25      #   ... o <= esta fracción del crecimiento del rodal
)

# Si se ejecuta desde ejecutar.R, la configuración de la zona sustituye a la de arriba
if (exists("aplicar_config")) cfg <- aplicar_config(cfg, "s04")

# ---- 1. Paquetes y utilidades --------------------------------------
pkgs  <- c("sf", "terra", "data.table")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) install.packages(faltan)
suppressPackageStartupMessages({ library(sf); library(terra); library(data.table) })

dir.create(cfg$dir_salida, recursive = TRUE, showWarnings = FALSE)
salida  <- function(...) file.path(cfg$dir_salida, ...)
informe <- salida("informe_rodales.txt")
cat("", file = informe)
log_msg <- function(...) { txt <- paste0(...); cat(txt, "\n"); cat(txt, "\n", file = informe, append = TRUE) }
guardar_png <- function(nombre, expr, ancho = 1800, alto = 1300) {
  png(salida(nombre), width = ancho, height = alto, res = 150)
  on.exit(dev.off())
  tryCatch(expr, error = function(e) log_msg("AVISO al dibujar ", nombre, ": ", conditionMessage(e)))
}
crs_txt <- paste0("EPSG:", cfg$epsg)

log_msg("RODALES AUTOMÁTICOS - ", format(Sys.time(), "%Y-%m-%d %H:%M"))
log_msg(strrep("=", 70))

# ---- 2. Entradas ---------------------------------------------------
aoi <- st_read(cfg$aoi, quiet = TRUE)
if (is.na(st_crs(aoi))) aoi <- st_set_crs(aoi, cfg$epsg)
aoi_u <- st_union(st_geometry(st_transform(aoi, cfg$epsg)))
v_aoi <- vect(aoi_u)

f_cel <- file.path(cfg$dir_masa, "celdas_masa.tif")
if (!file.exists(f_cel)) stop("No encuentro ", f_cel, ". Ejecuta antes el script 03.")
celdas <- rast(f_cel)
res_cel <- res(celdas)[1]
log_msg("Celdas de altura dominante: ", res_cel, " m")

# ---- 3. Tipo de masa por celda de delimitación ---------------------
log_msg("\n### Tipo de masa en celdas de ", cfg$res, " m")
fact2 <- max(1, round(cfg$res / res_cel))
h_top   <- aggregate(celdas$h_dom_reciente, fact = fact2, fun = "mean", na.rm = TRUE)
f_nuevo <- aggregate(celdas$estado == 3, fact = fact2, fun = "mean", na.rm = TRUE)
f_corta <- aggregate(celdas$estado == 2, fact = fact2, fun = "mean", na.rm = TRUE)
plantilla <- h_top

# Clases: 1 corta | 2 sin arbolado | 3 regenerado/plantación nueva | 4.. arbolado por altura
etiquetas_tipo <- c("corta reciente", "sin arbolado", "regenerado / plantación nueva",
                    paste0("arbolado ", c(cfg$h_arbolado, cfg$cortes_h), "-",
                           c(cfg$cortes_h, "más"), " m"))
etiquetas_tipo[length(etiquetas_tipo)] <- paste0("arbolado > ", tail(cfg$cortes_h, 1), " m")
clase_h <- classify(h_top, rbind(c(-Inf, cfg$h_arbolado, NA),
                                 cbind(c(cfg$h_arbolado, cfg$cortes_h),
                                       c(cfg$cortes_h, Inf),
                                       4:(3 + length(cfg$cortes_h) + 1))),
                    right = FALSE)
tipo <- ifel(!is.na(f_corta) & f_corta >= cfg$frac_corta, 1,
        ifel(is.na(h_top) | h_top < cfg$h_arbolado, 2,
        ifel(!is.na(f_nuevo) & f_nuevo >= cfg$frac_nuevo, 3, clase_h)))
tipo <- mask(tipo, v_aoi)
names(tipo) <- "tipo"

# ---- 4. Límites de propiedad (opcional) ----------------------------
parcela_idx <- plantilla; values(parcela_idx) <- 0
ids_parcela <- NULL
if (!is.null(cfg$parcelas) && file.exists(cfg$parcelas)) {
  log_msg("\n### Límites de propiedad: ", basename(cfg$parcelas))
  parc <- st_make_valid(st_transform(st_read(cfg$parcelas, quiet = TRUE), cfg$epsg))
  area  <- as.numeric(st_area(parc))
  perim <- as.numeric(st_length(st_cast(st_boundary(parc), "MULTILINESTRING")))
  ancho <- 2 * area / perim
  lineales <- ancho < cfg$ancho_lineal
  log_msg("Parcelas: ", nrow(parc), " | lineales descartadas (caminos, arroyos): ", sum(lineales))
  parc <- parc[!lineales, ]
  parc$idx <- seq_len(nrow(parc))
  ids_parcela <- as.character(parc[[cfg$campo_parcela]])
  parcela_idx <- rasterize(vect(parc), plantilla, field = "idx", background = 0)
}

# ---- 5. Rodales: combinar, filtrar manchas pequeñas, poligonizar ---
log_msg("\n### Delimitación de rodales")
zona <- parcela_idx * 10 + tipo
zona <- mask(zona, v_aoi)
celdas_min <- max(1, round(cfg$sup_minima * 1e4 / cfg$res^2))
zona <- sieve(zona, threshold = celdas_min, directions = 4)
zona <- mask(zona, v_aoi)

pol <- disagg(as.polygons(zona, dissolve = TRUE))
pol <- st_as_sf(pol)
names(pol)[1] <- "codigo"
pol <- pol[!is.na(pol$codigo), ]
pol <- st_cast(pol, "MULTIPOLYGON")

# Fundir los polígonos menores que la superficie mínima con el vecino con el
# que comparten más borde (los restos del filtro raster y del borde de la zona)
log_msg("Polígonos antes de fundir los pequeños: ", nrow(pol))
repeat {
  a  <- as.numeric(st_area(pol)) / 1e4
  pq <- which(a < cfg$sup_minima & pol$codigo >= 0)   # las islas marcadas (< 0) se dejan
  if (!length(pq)) break
  i  <- pq[which.min(a[pq])]
  vec <- setdiff(st_intersects(pol[i, ], pol)[[1]], i)
  if (!length(vec)) {                       # isla aislada: se elimina si es diminuta
    if (a[i] < 0.1) { pol <- pol[-i, ]; next }
    pol$codigo[i] <- -abs(pol$codigo[i]) - 0.5   # se conserva, marcada para no volver a tratarla
    next
  }
  borde_i <- st_boundary(st_geometry(pol)[i])
  largo <- vapply(vec, function(j) {
    x <- suppressWarnings(st_intersection(borde_i, st_boundary(st_geometry(pol)[j])))
    if (length(x)) sum(as.numeric(st_length(x))) else 0
  }, numeric(1))
  j <- vec[which.max(largo)]
  st_geometry(pol)[j] <- st_cast(st_union(st_geometry(pol)[j], st_geometry(pol)[i]), "MULTIPOLYGON")
  pol <- pol[-i, ]
}
pol$codigo <- ifelse(pol$codigo < 0, -pol$codigo - 0.5, pol$codigo)
# Recortar al límite de la zona (las celdas de borde lo sobrepasan)
pol <- suppressWarnings(st_intersection(st_make_valid(pol), aoi_u))
pol <- pol[st_geometry_type(pol) %in% c("POLYGON", "MULTIPOLYGON"), ]
pol <- st_cast(pol, "MULTIPOLYGON")
log_msg("Polígonos después: ", nrow(pol))
pol$id_rodal <- seq_len(nrow(pol))
pol$tipo_cod <- pol$codigo %% 10
pol$tipo     <- etiquetas_tipo[pol$tipo_cod]
pol$parcela  <- if (!is.null(ids_parcela)) {
  k <- pol$codigo %/% 10
  ifelse(k > 0, ids_parcela[pmax(k, 1)], NA_character_)
} else NA_character_
pol$area_ha <- round(as.numeric(st_area(pol)) / 1e4, 2)
pol <- pol[pol$area_ha > 0, ]
log_msg("Rodales delimitados: ", nrow(pol), " | superficie mediana ",
        round(median(pol$area_ha), 2), " ha | máxima ", round(max(pol$area_ha), 1), " ha")

# ---- 6. Estadísticas por rodal -------------------------------------
log_msg("\n### Crecimiento por rodal")
r_id <- rasterize(vect(pol), celdas, field = "id_rodal")
dt <- as.data.table(as.data.frame(c(celdas, r_id), na.rm = FALSE))
dt <- dt[!is.na(id_rodal) & !is.na(estado)]
ha_c <- res_cel^2 / 1e4

gen <- dt[, .(
  cubierta_pct  = round(100 * mean(cubierta, na.rm = TRUE)),
  h_dom_2023    = round(mean(h_dom_reciente[h_dom_reciente >= cfg$h_arbolado], na.rm = TRUE), 1),
  pct_continuo  = round(100 * mean(estado == 1), 1),
  pct_nuevo     = round(100 * mean(estado == 3), 1),
  pct_corta     = round(100 * mean(estado == 2), 1),
  pct_perdida   = round(100 * mean(estado == 4), 1),
  ritmo_nuevos  = round(median((h_dom_reciente / intervalo_anios)[estado == 3], na.rm = TRUE), 2)
), by = id_rodal]

dom <- dt[estado == 1, .(
  n_celdas_cont = .N,
  h_dom_antes   = round(mean(h_dom_antes), 1),
  crec_dom      = round(mean(crec_m_anio), 3),
  crec_mediana  = round(median(crec_m_anio), 3),
  ic95_dom      = round(1.96 * sd(crec_m_anio) / sqrt(.N), 3)
), by = id_rodal]

pol <- merge(pol, as.data.frame(merge(gen, dom, by = "id_rodal", all.x = TRUE)),
             by = "id_rodal", all.x = TRUE)
pol$crec_fiable <- !is.na(pol$n_celdas_cont) & pol$n_celdas_cont >= cfg$min_celdas &
                   !is.na(pol$ic95_dom) &
                   pol$ic95_dom <= pmax(cfg$ic_abs, cfg$ic_rel * abs(pol$crec_dom))
# En cortas y zonas sin arbolado el crecimiento dominante no tiene sentido
no_aplica <- pol$tipo_cod %in% c(1, 2)
pol$crec_dom[no_aplica] <- NA
pol$crec_mediana[no_aplica] <- NA
pol$ic95_dom[no_aplica] <- NA
pol$crec_fiable[no_aplica] <- FALSE
pol$codigo <- NULL

# ---- 7. Informe y salidas ------------------------------------------
res_tipo <- as.data.table(st_drop_geometry(pol))[, .(
  rodales   = .N,
  ha        = round(sum(area_ha), 1),
  crec_dom  = round(weighted.mean(crec_dom, area_ha, na.rm = TRUE), 2),
  h_dom     = round(weighted.mean(h_dom_2023, area_ha, na.rm = TRUE), 1),
  ritmo_nuevos = round(weighted.mean(ritmo_nuevos, area_ha, na.rm = TRUE), 2),
  fiables   = sum(crec_fiable)), by = tipo][order(tipo)]
log_msg("Resumen por tipo de masa (medias ponderadas por superficie):")
for (k in seq_len(nrow(res_tipo))) with(res_tipo[k], log_msg(sprintf(
  "   %-32s %4d rodales | %6.1f ha | h dom %5s m | crec. dominante %5s m/año | fiables %d",
  tipo, rodales, ha, ifelse(is.na(h_dom), "-", h_dom), ifelse(is.na(crec_dom), "-", crec_dom), fiables)))
log_msg("\nRodales con crecimiento fiable: ", sum(pol$crec_fiable), " de ", nrow(pol),
        " (", round(100 * sum(pol$area_ha[pol$crec_fiable]) / sum(pol$area_ha)), "% de la superficie)")

st_write(pol, salida("rodales_lidar.gpkg"), delete_dsn = TRUE, quiet = TRUE)
fwrite(st_drop_geometry(pol), salida("rodales_lidar.csv"))
fwrite(res_tipo, salida("resumen_por_tipo.csv"))
writeRaster(tipo, salida("tipo_masa_20m.tif"), overwrite = TRUE, datatype = "INT1U")

guardar_png("rodales_tipo.png", {
  cols <- c("firebrick", "grey85", "gold", "#a1d99b", "#41ab5d", "#00441b")[seq_along(etiquetas_tipo)]
  plot(st_geometry(pol), col = cols[pol$tipo_cod], border = "grey30", lwd = 0.4,
       main = "Rodales automáticos: tipo de masa")
  legend("topright", legend = etiquetas_tipo, fill = cols, cex = 0.8, bg = "white")
})
guardar_png("rodales_crecimiento_dominante.png", {
  # Escala adaptada a la zona: de 0 al percentil 95 de los rodales (redondeado)
  pal  <- hcl.colors(30, "viridis")
  vmax <- max(0.1, as.numeric(quantile(pol$crec_dom, 0.95, na.rm = TRUE)))
  vmax <- ceiling(vmax / 10^floor(log10(vmax)) * 2) / 2 * 10^floor(log10(vmax))
  v    <- pmin(pmax(pol$crec_dom, 0), vmax)
  colr <- ifelse(is.na(v), "white", pal[pmax(1, ceiling(v / vmax * 30))])
  plot(st_geometry(pol), col = colr, border = ifelse(pol$crec_fiable, "grey30", "red"), lwd = 0.5,
       main = "Crecimiento de la altura dominante por rodal (m/año; borde rojo = poco fiable)")
  marcas <- seq(0, vmax, length.out = 5)
  dec <- max(0, -floor(log10(vmax / 4)))
  legend("topright", legend = c(formatC(marcas[-5], format = "f", digits = dec),
                                paste0(formatC(vmax, format = "f", digits = dec), "+")),
         fill = pal[c(1, 8, 15, 23, 30)], title = "m/año", cex = 0.8, bg = "white")
})

log_msg("\nCapa de rodales: ", normalizePath(salida("rodales_lidar.gpkg")))

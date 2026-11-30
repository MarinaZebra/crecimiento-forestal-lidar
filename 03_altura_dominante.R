# =====================================================================
# 03_altura_dominante.R
# Crecimiento de la ALTURA DOMINANTE por masa, sin identificar árboles.
#
# Enfoque por áreas (rejilla), equivalente al criterio de Assmann:
#   - la zona se divide en celdas de 10 x 10 m = 100 celdas por hectárea;
#   - en cada celda, el percentil 99 del CHM (la parte más alta del dosel)
#     representa la altura de su árbol dominante -> 100 "dominantes" por ha;
#   - crecimiento = (altura dominante reciente - antigua) / intervalo real.
# No hay detección ni segmentación de copas: el resultado no depende de
# parámetros de forma de copa ni de la especie.
#
# Cada celda recibe un estado: continuo, nuevo arbolado, corta, pérdida de
# altura, sin arbolado o atípico. Solo las celdas "continuo" entran en el
# crecimiento.
#
# Necesita las salidas de 02_preparacion.R (CHM de ambas fechas e intervalo).
# =====================================================================

# ---- 0. Configuración (EDITA AQUÍ) ----------------------------------
cfg <- list(
  dir_prep   = "salidas/02_preparacion",
  aoi        = "datos/aoi/Parcela_bosque.shp",
  epsg       = 25830,
  dir_salida = "salidas/03_masa",

  res_celda   = 10,      # m: 10 m -> 100 celdas/ha = 100 árboles dominantes/ha (Assmann)
  percentil   = 0.99,    # percentil del CHM en la celda que representa al dominante
  h_arbolado  = 5,       # m: por encima hay arbolado
  h_raso      = 2,       # m: por debajo no hay arbolado
  perdida_max = -1,      # m (cambio total): por debajo -> "pérdida de altura"
  crec_max    = 4        # m/año: por encima -> "atípico"
)

# Si se ejecuta desde ejecutar.R, la configuración de la zona sustituye a la de arriba
if (exists("aplicar_config")) cfg <- aplicar_config(cfg, "s03")

# ---- 1. Paquetes y utilidades --------------------------------------
pkgs  <- c("sf", "terra", "data.table")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) install.packages(faltan)
suppressPackageStartupMessages({ library(sf); library(terra); library(data.table) })

dir.create(cfg$dir_salida, recursive = TRUE, showWarnings = FALSE)
salida  <- function(...) file.path(cfg$dir_salida, ...)
entrada <- function(...) file.path(cfg$dir_prep, ...)
informe <- salida("informe_masa.txt")
cat("", file = informe)
log_msg <- function(...) { txt <- paste0(...); cat(txt, "\n"); cat(txt, "\n", file = informe, append = TRUE) }
guardar_png <- function(nombre, expr, ancho = 1600, alto = 1300) {
  png(salida(nombre), width = ancho, height = alto, res = 150)
  on.exit(dev.off())
  tryCatch(expr, error = function(e) log_msg("AVISO al dibujar ", nombre, ": ", conditionMessage(e)))
}
q <- function(v, p = c(0.05, 0.25, 0.5, 0.75, 0.95)) round(quantile(v, p, na.rm = TRUE, names = FALSE), 2)

log_msg("ALTURA DOMINANTE POR MASA - ", format(Sys.time(), "%Y-%m-%d %H:%M"))
log_msg(strrep("=", 70))
log_msg("Celda: ", cfg$res_celda, " x ", cfg$res_celda, " m (", round(1e4 / cfg$res_celda^2),
        " celdas/ha) | altura dominante = percentil ", cfg$percentil * 100, " del CHM en la celda")

# ---- 2. Entradas ---------------------------------------------------
ficheros <- c("chm_cob2.tif", "chm_cob3.tif", "intervalo_anios.tif")
rutas <- entrada(ficheros)
if (!all(file.exists(rutas)))
  stop("Faltan salidas del script 02: ", paste(ficheros[!file.exists(rutas)], collapse = ", "))
chm2 <- rast(rutas[1]); chm3 <- rast(rutas[2]); interv <- rast(rutas[3])
if (!compareGeom(chm2, chm3, stopOnError = FALSE)) chm2 <- resample(chm2, chm3)
if (!compareGeom(interv, chm3, stopOnError = FALSE)) interv <- resample(interv, chm3)

aoi <- st_read(cfg$aoi, quiet = TRUE)
if (is.na(st_crs(aoi))) aoi <- st_set_crs(aoi, cfg$epsg)
aoi_u <- st_union(st_geometry(st_transform(aoi, cfg$epsg)))
v_aoi <- vect(aoi_u)
area_aoi_ha <- as.numeric(st_area(aoi_u)) / 1e4

# ---- 3. Altura dominante por celda ---------------------------------
log_msg("\n### Altura dominante por celda")
fact <- max(1, round(cfg$res_celda / res(chm3)[1]))
pctl <- function(v, ...) {
  v <- v[!is.na(v)]
  if (length(v) < 4) return(NA_real_)          # celda casi vacía (borde de la zona)
  quantile(v, cfg$percentil, names = FALSE)
}
hd2 <- aggregate(chm2, fact = fact, fun = pctl)
hd3 <- aggregate(chm3, fact = fact, fun = pctl)
int <- aggregate(interv, fact = fact, fun = "mean", na.rm = TRUE)
cub <- aggregate(chm3 >= cfg$h_arbolado, fact = fact, fun = "mean", na.rm = TRUE)  # fracción de cabida cubierta

dif  <- hd3 - hd2
crec <- dif / int

# Estados: 1 continuo | 2 corta | 3 nuevo arbolado | 4 pérdida de altura |
#          5 sin arbolado | 6 atípico
estado <- ifel(is.na(hd2) | is.na(hd3) | is.na(int), NA,
          ifel(hd2 >= cfg$h_arbolado & hd3 < cfg$h_raso, 2,
          ifel(hd2 < cfg$h_raso & hd3 >= cfg$h_arbolado, 3,
          ifel(hd2 < cfg$h_arbolado & hd3 < cfg$h_arbolado, 5,
          ifel(dif < cfg$perdida_max, 4,
          ifel(hd3 < cfg$h_arbolado, 5,
          ifel(crec > cfg$crec_max, 6, 1)))))))
etiquetas <- c("continuo", "corta", "nuevo arbolado", "pérdida de altura", "sin arbolado", "atípico")

capas <- c(hd2, hd3, dif, crec, int, cub, estado)
names(capas) <- c("h_dom_antes", "h_dom_reciente", "cambio_m", "crec_m_anio",
                  "intervalo_anios", "cubierta", "estado")
capas <- mask(crop(capas, v_aoi), v_aoi)
writeRaster(capas, salida("celdas_masa.tif"), overwrite = TRUE)

dt <- as.data.table(as.data.frame(capas, xy = TRUE, na.rm = FALSE))
dt <- dt[!is.na(estado)]
ha_celda <- cfg$res_celda^2 / 1e4
log_msg("Celdas en la zona: ", format(nrow(dt), big.mark = "."), " (",
        round(nrow(dt) * ha_celda, 1), " ha)")

# ---- 4. Resumen -----------------------------------------------------
log_msg("\n### Estado de las celdas")
fr <- dt[, .(ha = round(.N * ha_celda, 1)), by = estado][order(estado)]
fr[, pct := round(100 * ha / sum(ha), 1)]
for (k in seq_len(nrow(fr)))
  log_msg(sprintf("   %-20s %7.1f ha (%4.1f%%)", etiquetas[fr$estado[k]], fr$ha[k], fr$pct[k]))

cont <- dt[estado == 1]
if (nrow(cont)) {
  qc <- q(cont$crec_m_anio)
  log_msg("\n### Crecimiento de la altura dominante (celdas 'continuo', ",
          round(nrow(cont) * ha_celda, 1), " ha)")
  log_msg("   mediana ", qc[3], " m/año | P25-P75: ", qc[2], " a ", qc[4],
          " | P5-P95: ", qc[1], " a ", qc[5])
  log_msg("   media ", round(mean(cont$crec_m_anio), 2), " m/año | altura dominante media: ",
          round(mean(cont$h_dom_antes), 1), " m antes -> ", round(mean(cont$h_dom_reciente), 1), " m")

  cortes <- c(2, 5, 10, 15, 20, 25, 30, 40, Inf)
  cont[, clase_h := cut(h_dom_antes, cortes, right = FALSE,
                        labels = c("2-5", "5-10", "10-15", "15-20", "20-25", "25-30", "30-40", ">40"))]
  por_h <- cont[, .(ha = round(.N * ha_celda, 1), crec_mediana = round(median(crec_m_anio), 2),
                    crec_p25 = round(quantile(crec_m_anio, .25), 2),
                    crec_p75 = round(quantile(crec_m_anio, .75), 2)), by = clase_h][order(clase_h)]
  log_msg("\nCrecimiento (m/año) por clase de altura dominante en la fecha antigua:")
  for (k in seq_len(nrow(por_h)))
    log_msg(sprintf("   %-6s m: %7.1f ha | mediana %5.2f | P25-P75 %5.2f a %5.2f",
                    por_h$clase_h[k], por_h$ha[k], por_h$crec_mediana[k], por_h$crec_p25[k], por_h$crec_p75[k]))
  fwrite(por_h, salida("crecimiento_por_clase_altura.csv"))
}
nuevo <- dt[estado == 3]
if (nrow(nuevo))
  log_msg("\nNuevo arbolado (", round(nrow(nuevo) * ha_celda, 1), " ha): altura dominante actual mediana ",
          round(median(nuevo$h_dom_reciente), 1), " m -> ritmo mínimo ",
          round(median(nuevo$h_dom_reciente / nuevo$intervalo_anios), 2), " m/año")
log_msg("Fracción de cabida cubierta media (arbolado > ", cfg$h_arbolado, " m): ",
        round(100 * mean(dt$cubierta, na.rm = TRUE)), "%")

# ---- 5. Figuras -----------------------------------------------------
escala_max <- function(v) {
  m <- max(0.1, quantile(v, 0.95, na.rm = TRUE))
  e <- 10^floor(log10(m)); ceiling(m / e * 2) / 2 * e
}
if (nrow(cont)) {
  vmax <- escala_max(cont$crec_m_anio)
  crec_c <- mask(capas$crec_m_anio, capas$estado == 1, maskvalues = c(0, NA))
  guardar_png("mapa_crecimiento_dominante.png", {
    plot(clamp(crec_c, 0, vmax, values = TRUE), range = c(0, vmax), col = hcl.colors(50, "viridis"),
         main = paste0("Crecimiento de la altura dominante (celdas de ", cfg$res_celda, " m, m/año)"))
    plot(v_aoi, add = TRUE, border = "black")
  })
  guardar_png("histograma_crecimiento.png", {
    v <- cont$crec_m_anio; lim <- quantile(v, c(0.005, 0.995))
    hist(v[v >= lim[1] & v <= lim[2]], breaks = 60, col = "grey60", border = NA,
         main = "Crecimiento de la altura dominante (celdas 'continuo')", xlab = "m/año")
    abline(v = median(v), col = "firebrick", lwd = 2)
  }, ancho = 1400, alto = 1000)
  guardar_png("crecimiento_vs_altura.png", {
    mu <- cont[sample(.N, min(.N, 20000))]
    plot(mu$h_dom_antes, mu$crec_m_anio, pch = 16, cex = 0.3, col = rgb(0, 0, 0, 0.2),
         xlab = "Altura dominante en la fecha antigua (m)", ylab = "Crecimiento (m/año)",
         main = "Crecimiento según la altura dominante inicial")
    abline(h = 0, lty = 2)
  }, ancho = 1400, alto = 1100)
}
guardar_png("mapa_estado_celdas.png", {
  plot(capas$estado, type = "classes", levels = etiquetas,
       col = c("forestgreen", "firebrick", "gold", "darkorange", "grey90", "purple"),
       main = "Estado de las celdas entre vuelos", mar = c(3.1, 3.1, 2.1, 12))
  plot(v_aoi, add = TRUE, border = "black")
}, ancho = 1900)

log_msg("\nResultados en: ", normalizePath(cfg$dir_salida))

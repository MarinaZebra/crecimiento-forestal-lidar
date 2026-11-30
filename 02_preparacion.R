# =====================================================================
# 02_preparacion.R
# Preparación de las dos coberturas LiDAR para medir crecimiento:
#
#   1. Recorte a la zona de estudio (+ margen), limpieza de ruido y de
#      puntos duplicados, retesalado a 500 m y asignación de CRS
#   2. MDT de cada fecha y co-registro vertical: el desfase se estima SOLO
#      en terreno abierto, llano y estable (no bajo el arbolado)
#   3. MDT común y máscara de "suelo dudoso" (donde los dos suelos discrepan)
#   4. Normalización de las dos nubes con el MDT común (usando TODOS los
#      puntos que no son ruido, porque la clase 12 domina en la 2ª cobertura)
#   5. CHM de cada fecha, diferencia, intervalo real entre vuelos (GPS time)
#      y primera clasificación del cambio: continuo / corta / nuevo
#
# Salidas en cfg$dir_salida. Las teselas generadas se reutilizan si vuelves
# a ejecutarlo (pon rehacer = TRUE para regenerarlas).
# =====================================================================

# ---- 0. Configuración (EDITA AQUÍ) ----------------------------------
cfg <- list(
  dir_cob2     = "datos/lidar/cob2",
  dir_cob3     = "datos/lidar/cob3",
  patron_cob2  = "IRC",          # la 2ª cobertura viene duplicada en -RGB e -IRC
  patron_cob3  = "",
  epsg         = 25830,
  aoi          = "datos/aoi/Parcela_bosque.shp",
  margen       = 50,             # m alrededor de la zona de estudio
  dir_salida   = "salidas/02_preparacion",
  tam_tesela   = 500,            # m, tamaño de las teselas de trabajo
  clases_ruido = c(7, 18),

  # Co-registro vertical
  res_mdt        = 1,            # m
  rango_max      = 0.30,         # m: variación de cota máxima en la celda (terreno despejado)
  pendiente_max  = 5,            # grados
  min_celdas_estables = 500,
  mdt_comun      = "cob3",       # MDT para normalizar ambas fechas: "cob3" o "cob2"
  umbral_suelo_dudoso = 0.5,     # m de discrepancia entre suelos para marcar "dudoso"

  # Normalización y CHM
  h_max        = 60,             # m, alturas superiores se consideran ruido
  res_chm      = 0.5,            # m
  # Clases que entran en el CHM: sin clasificar (0,1), suelo (2), vegetación (3-5)
  # y solape (12, mayoritaria en la 2ª cobertura). Quedan fuera edificios (6),
  # ruido (7, 18), cables y torres (13-16), puentes (17) y clases no estándar.
  clases_chm   = c(0, 1, 2, 3, 4, 5, 12),
  subcirculo   = 0.15,           # m, para rellenar huecos del CHM
  h_arbol      = 5,              # m, umbral de "hay arbolado"
  h_baja       = 2,              # m, umbral de "no hay arbolado"
  res_fechas   = 20,             # m, celda del mapa de fechas de vuelo

  rehacer      = FALSE,
  n_hilos      = 2
)

# Si se ejecuta desde ejecutar.R, la configuración de la zona sustituye a la de arriba
if (exists("aplicar_config")) cfg <- aplicar_config(cfg, "s02")

# ---- 1. Paquetes y utilidades --------------------------------------
pkgs  <- c("lidR", "sf", "terra", "future")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) install.packages(faltan)
suppressPackageStartupMessages({
  library(lidR); library(sf); library(terra); library(future)
})
if (cfg$n_hilos > 1) plan(multisession, workers = cfg$n_hilos) else plan(sequential)

dir.create(cfg$dir_salida, recursive = TRUE, showWarnings = FALSE)
salida <- function(...) file.path(cfg$dir_salida, ...)
informe <- salida("informe_preparacion.txt")
cat("", file = informe)
t_inicio <- Sys.time()
log_msg <- function(...) {
  mins <- round(as.numeric(difftime(Sys.time(), t_inicio, units = "mins")))
  txt <- paste0(...)
  if (startsWith(txt, "\n###")) txt <- paste0(txt, "   [", mins, " min transcurridos]")
  cat(txt, "\n")
  cat(txt, "\n", file = informe, append = TRUE)
}
crs_txt <- paste0("EPSG:", cfg$epsg)
fija_crs <- function(r) { terra::crs(r) <- crs_txt; r }
alinear <- function(r, ref, metodo = "bilinear") {
  if (terra::compareGeom(r, ref, stopOnError = FALSE)) return(r)
  terra::resample(r, ref, method = metodo)
}
guardar_png <- function(nombre, expr, ancho = 1600, alto = 1300) {
  png(salida(nombre), width = ancho, height = alto, res = 150)
  on.exit(dev.off())
  tryCatch(expr, error = function(e) log_msg("AVISO al dibujar ", nombre, ": ", conditionMessage(e)))
}

log_msg("PREPARACIÓN LiDAR - ", format(Sys.time(), "%Y-%m-%d %H:%M"))
log_msg(strrep("=", 70))

# ---- 2. Zona de estudio --------------------------------------------
if (!file.exists(cfg$aoi)) stop("No encuentro la zona de estudio: ", cfg$aoi)
aoi <- sf::st_read(cfg$aoi, quiet = TRUE)
if (is.na(sf::st_crs(aoi))) aoi <- sf::st_set_crs(aoi, cfg$epsg)
aoi      <- sf::st_transform(aoi, cfg$epsg)
aoi_u    <- sf::st_union(sf::st_geometry(aoi))
aoi_buf  <- sf::st_buffer(aoi_u, cfg$margen)
bb       <- sf::st_bbox(aoi_buf)
v_aoi    <- terra::vect(aoi_u)
v_buf    <- terra::vect(aoi_buf)
filtro_xy <- sprintf("-keep_xy %.2f %.2f %.2f %.2f", bb["xmin"], bb["ymin"], bb["xmax"], bb["ymax"])
log_msg("Zona de estudio: ", round(as.numeric(sf::st_area(aoi_u)) / 1e6, 2), " km2 (+ margen de ", cfg$margen, " m)")

# ---- 3. Paso 1: recorte, limpieza y retesalado ---------------------
indexar <- function(ficheros) {
  # Índice espacial .lax: permite leer solo la parte de cada fichero que se
  # necesita en vez de recorrerlo entero en cada bloque. Se crea una sola vez.
  sin_indice <- ficheros[!file.exists(sub("\\.[^.]+$", ".lax", ficheros))]
  if (length(sin_indice)) {
    log_msg("Creando índice espacial (.lax) de ", length(sin_indice), " ficheros (solo la primera vez)...")
    for (f in sin_indice) rlas::writelax(f)
  }
}

leer_cobertura <- function(dir, patron = "") {
  f <- list.files(dir, pattern = "\\.(laz|las)$", full.names = TRUE, ignore.case = TRUE)
  if (nzchar(patron)) f <- f[grepl(patron, basename(f), fixed = TRUE)]
  if (!length(f)) stop("No hay ficheros en ", dir)
  indexar(f)
  ctg <- readLAScatalog(f, progress = FALSE)
  sf::st_crs(ctg) <- cfg$epsg
  ctg
}

limpiar_tesela <- function(las, epsg) {
  if (is.empty(las)) return(NULL)
  las <- filter_duplicates(las)          # elimina repetidos de teselas solapadas
  sf::st_crs(las) <- epsg                # deja el CRS escrito en la cabecera
  las
}

preparar_cobertura <- function(dir, patron, nombre) {
  dir_out <- salida("teselas", nombre)
  existentes <- list.files(dir_out, "\\.laz$", full.names = TRUE)
  if (length(existentes) && !cfg$rehacer) {
    log_msg(nombre, ": reutilizando ", length(existentes), " teselas ya preparadas")
  } else {
    unlink(dir_out, recursive = TRUE)
    dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
    ctg <- leer_cobertura(dir, patron)
    ctg <- catalog_intersect(ctg, aoi_buf)
    opt_filter(ctg) <- paste(filtro_xy, "-drop_withheld -drop_class",
                             paste(cfg$clases_ruido, collapse = " "))
    opt_chunk_size(ctg)      <- cfg$tam_tesela
    opt_chunk_alignment(ctg) <- c(0, 0)
    opt_chunk_buffer(ctg)    <- 0
    opt_laz_compression(ctg) <- TRUE
    opt_output_files(ctg)    <- file.path(dir_out, paste0(nombre, "_{XLEFT}_{YBOTTOM}"))
    log_msg(nombre, ": recortando y limpiando...")
    invisible(catalog_map(ctg, limpiar_tesela, epsg = cfg$epsg))
    existentes <- list.files(dir_out, "\\.laz$", full.names = TRUE)
    log_msg(nombre, ": ", length(existentes), " teselas de ", cfg$tam_tesela, " m generadas")
  }
  indexar(existentes)
  ctg <- readLAScatalog(existentes, progress = FALSE)
  sf::st_crs(ctg) <- cfg$epsg
  ctg
}

log_msg("\n### Paso 1: recorte y limpieza")
t2 <- preparar_cobertura(cfg$dir_cob2, cfg$patron_cob2, "cob2")
t3 <- preparar_cobertura(cfg$dir_cob3, cfg$patron_cob3, "cob3")

# ---- 4. Paso 2: MDT de cada fecha y co-registro vertical ----------
log_msg("\n### Paso 2: co-registro vertical")

f_desp   <- salida("desplazamiento_vertical.txt")
ruta_mdt <- normalizePath(salida("mdt_comun.tif"), mustWork = FALSE)
f_dudoso <- salida("suelo_dudoso.tif")
pasos23_hechos <- !cfg$rehacer && all(file.exists(c(f_desp, ruta_mdt, f_dudoso)))

if (pasos23_hechos) {
  desplaz <- as.numeric(readLines(f_desp)[1])
  dudoso  <- terra::rast(f_dudoso)
  log_msg("Reutilizando co-registro y MDT común ya calculados (desfase aplicado a cob2: ",
          round(desplaz, 3), " m)")
} else {

mdt_de <- function(ctg) {
  opt_chunk_buffer(ctg) <- 20
  opt_progress(ctg)     <- FALSE
  opt_select(ctg)       <- "xyzc"          # solo lo necesario: ahorra RAM
  opt_filter(ctg)       <- "-keep_class 2"
  fija_crs(rasterize_terrain(ctg, res = cfg$res_mdt, algorithm = tin()))
}
rango_de <- function(ctg) {
  opt_chunk_buffer(ctg) <- 0
  opt_progress(ctg)     <- FALSE
  opt_select(ctg)       <- "xyz"
  fija_crs(pixel_metrics(ctg, ~list(rango = max(Z) - min(Z), n = length(Z)), res = cfg$res_mdt))
}

mdt3 <- terra::crop(mdt_de(t3), v_buf)
mdt2 <- alinear(mdt_de(t2), mdt3)
r3   <- alinear(rango_de(t3), mdt3, "near")
r2   <- alinear(rango_de(t2), mdt3, "near")
pend <- terra::terrain(mdt3, v = "slope", unit = "degrees")

estable <- (r2$rango <= cfg$rango_max) & (r3$rango <= cfg$rango_max) &
           (r2$n >= 3) & (r3$n >= 3) & (pend <= cfg$pendiente_max)
d     <- mdt3 - mdt2
d_est <- terra::ifel(estable, d, NA)
tab   <- as.data.frame(d_est, xy = TRUE, na.rm = TRUE)
names(tab)[3] <- "d"

desplaz <- 0
if (nrow(tab) >= 50) {
  med <- median(tab$d); mad_d <- mad(tab$d)
  tab <- tab[abs(tab$d - med) <= 5 * max(mad_d, 0.01), ]     # quita valores atípicos
  desplaz <- median(tab$d)
  log_msg("Celdas estables (abiertas, llanas, ", cfg$res_mdt, " m): ", nrow(tab),
          " (", round(nrow(tab) * cfg$res_mdt^2 / 1e4, 1), " ha)")
  log_msg("Desfase vertical cob3 - cob2 en zonas estables: mediana ", round(desplaz, 3),
          " m | MAD ", round(mad(tab$d), 3), " m")
  # ¿Hay inclinación (desfase que cambia en el espacio)?
  mues <- tab[sample(nrow(tab), min(nrow(tab), 50000)), ]
  ajuste <- lm(d ~ x + y, data = mues)
  esquinas <- data.frame(x = c(bb["xmin"], bb["xmax"], bb["xmin"], bb["xmax"]),
                         y = c(bb["ymin"], bb["ymin"], bb["ymax"], bb["ymax"]))
  var_plano <- diff(range(predict(ajuste, esquinas)))
  log_msg("Variación del desfase a lo ancho de la zona (ajuste plano): ", round(var_plano, 3), " m",
          if (var_plano > 0.10) "  -> AVISO: hay inclinación, valorar corrección por plano" else "  -> despreciable")
  if (nrow(tab) < cfg$min_celdas_estables)
    log_msg("AVISO: pocas celdas estables; el desfase es poco fiable. Revisa rango_max/pendiente_max.")
} else {
  log_msg("AVISO: casi no hay terreno estable para estimar el desfase. Se usa desplazamiento 0.")
}
log_msg("Corrección aplicada a cob2: Z + ", round(desplaz, 3), " m")

guardar_png("zonas_estables.png", {
  terra::plot(terra::ifel(estable, 1, NA), col = "darkorange", legend = FALSE,
              main = "Celdas usadas para el co-registro (terreno abierto y llano)")
  terra::plot(v_aoi, add = TRUE, border = "darkgreen", lwd = 2)
})

# ---- 5. Paso 3: MDT común y máscara de suelo dudoso ---------------
log_msg("\n### Paso 3: MDT común (", cfg$mdt_comun, ")")
mdt2c   <- mdt2 + desplaz
mdt_com <- if (cfg$mdt_comun == "cob2") mdt2c else mdt3
mdt_com <- terra::focal(mdt_com, w = 5, fun = "mean", na.policy = "only", na.rm = TRUE)
terra::writeRaster(mdt_com, ruta_mdt, overwrite = TRUE)

dif_suelo <- mdt3 - mdt2c
dudoso    <- abs(dif_suelo) > cfg$umbral_suelo_dudoso
terra::writeRaster(dif_suelo, salida("dif_suelo_corregida.tif"), overwrite = TRUE)
terra::writeRaster(dudoso, f_dudoso, overwrite = TRUE, datatype = "INT1U")
pct_dud <- terra::global(terra::mask(dudoso, v_aoi), "mean", na.rm = TRUE)[1, 1]
log_msg("Zona de estudio con suelo dudoso (|dif| > ", cfg$umbral_suelo_dudoso, " m): ",
        round(100 * pct_dud, 1), "%")
writeLines(as.character(desplaz), f_desp)   # se guarda al final: marca que los pasos 2-3 terminaron
}

# ---- 6. Paso 4: normalización --------------------------------------
log_msg("\n### Paso 4: normalización de alturas")
normalizar <- function(las, ruta_mdt, desplazamiento, h_max, epsg) {
  if (is.empty(las)) return(NULL)
  mdt  <- terra::rast(ruta_mdt)
  zt   <- terra::extract(mdt, cbind(las$X, las$Y))[, 1]
  znew <- las$Z + desplazamiento - zt
  keep <- !is.na(znew) & znew >= -1 & znew <= h_max
  if (!any(keep)) return(NULL)
  las@data   <- las@data[keep]
  las@data$Z <- pmax(znew[keep], 0)
  las <- las_quantize(las)
  las <- las_update(las)
  sf::st_crs(las) <- epsg
  las
}

normalizar_cobertura <- function(ctg, nombre, desplazamiento) {
  dir_out <- salida("normalizado", nombre)
  existentes <- list.files(dir_out, "\\.laz$", full.names = TRUE)
  marca      <- file.path(dir_out, "_COMPLETADO")
  # Se reutiliza si la normalización terminó (marca) o, en ejecuciones anteriores
  # a esta versión, si hay casi tantas teselas como en la entrada (las del borde
  # pueden quedar vacías y no se escriben).
  terminado <- file.exists(marca) ||
               (length(existentes) >= length(ctg$filename) - 3 && length(existentes) > 0)
  if (!terminado && length(existentes))
    log_msg(nombre, ": normalización incompleta (", length(existentes), " de ",
            length(ctg$filename), " teselas). Se rehace.")
  if (!terminado || cfg$rehacer) {
    unlink(dir_out, recursive = TRUE)
    dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
    opt_chunk_size(ctg)      <- 0
    opt_chunk_buffer(ctg)    <- 0
    opt_laz_compression(ctg) <- TRUE
    opt_output_files(ctg)    <- file.path(dir_out, "{ORIGINALFILENAME}_norm")
    invisible(catalog_map(ctg, normalizar, ruta_mdt = ruta_mdt,
                          desplazamiento = desplazamiento, h_max = cfg$h_max, epsg = cfg$epsg))
    existentes <- list.files(dir_out, "\\.laz$", full.names = TRUE)
    writeLines(format(Sys.time()), marca)
  }
  log_msg(nombre, ": ", length(existentes), " teselas normalizadas")
  out <- readLAScatalog(existentes, progress = FALSE)
  sf::st_crs(out) <- cfg$epsg
  out
}
n2 <- normalizar_cobertura(t2, "cob2", desplaz)
n3 <- normalizar_cobertura(t3, "cob3", 0)

# ---- 7. Paso 5: CHM, fechas y cambio ------------------------------
log_msg("\n### Paso 5: modelos de altura de copa (", cfg$res_chm, " m)")
chm_de <- function(ctg) {
  opt_chunk_buffer(ctg) <- 2
  opt_progress(ctg)     <- FALSE
  opt_select(ctg)       <- "xyzrc"
  opt_filter(ctg)       <- paste("-keep_class", paste(cfg$clases_chm, collapse = " "))
  r <- fija_crs(rasterize_canopy(ctg, res = cfg$res_chm, algorithm = p2r(subcircle = cfg$subcirculo)))
  terra::focal(r, w = 3, fun = "median", na.policy = "only", na.rm = TRUE)
}
fecha_de <- function(ctg) {
  # Para la fecha basta una pequeña muestra de puntos (todos los de una celda
  # de 20 m son del mismo vuelo); se procesa sin paralelo para ahorrar RAM.
  opt_chunk_buffer(ctg) <- 0
  opt_progress(ctg)     <- FALSE
  opt_select(ctg)       <- "xyzt"
  opt_filter(ctg)       <- "-keep_first -keep_random_fraction 0.05"
  plan_previo <- plan(sequential)
  on.exit(plan(plan_previo))
  gc()
  fija_crs(pixel_metrics(ctg, ~median(gpstime), res = cfg$res_fechas))
}

f_chm2 <- salida("chm_cob2.tif"); f_chm3 <- salida("chm_cob3.tif")
f_chm_cfg <- salida("chm_config.txt")
firma_chm <- paste("res", cfg$res_chm, "subcirculo", cfg$subcirculo,
                   "clases", paste(cfg$clases_chm, collapse = ","))
chm_valido <- !cfg$rehacer && all(file.exists(c(f_chm2, f_chm3, f_chm_cfg))) &&
              identical(readLines(f_chm_cfg)[1], firma_chm)
if (chm_valido) {
  log_msg("Reutilizando CHM ya calculados")
  chm2 <- terra::rast(f_chm2); chm3 <- terra::rast(f_chm3)
} else {
  chm3 <- terra::mask(terra::crop(chm_de(n3), v_aoi), v_aoi)
  chm2 <- terra::mask(alinear(chm_de(n2), chm3), v_aoi)
  names(chm2) <- "chm_cob2"; names(chm3) <- "chm_cob3"
  terra::writeRaster(chm2, f_chm2, overwrite = TRUE)
  terra::writeRaster(chm3, f_chm3, overwrite = TRUE)
  writeLines(firma_chm, f_chm_cfg)   # con qué parámetros se hicieron los CHM
}

# Intervalo real entre vuelos (años) a partir del GPS time de los puntos
f2 <- fecha_de(n2); f3 <- fecha_de(n3)
f2 <- alinear(f2, f3)
interv20 <- (f3 - f2) / 86400 / 365.25
v_int    <- terra::values(interv20, na.rm = TRUE)
if (!length(v_int)) stop("No se ha podido calcular el intervalo entre vuelos (mapa de fechas vacío). ",
                         "Prueba con n_hilos = 1 y cierra otros programas.")
med_int  <- median(v_int)
log_msg("Intervalo entre vuelos: mediana ", round(med_int, 2), " años | rango ",
        round(min(v_int), 2), " a ", round(max(v_int), 2), " años")
interv <- terra::ifel(is.na(interv20), med_int, interv20)
interv <- terra::mask(alinear(interv, chm3), v_aoi)
names(interv) <- "intervalo_anios"
terra::writeRaster(interv, salida("intervalo_anios.tif"), overwrite = TRUE)

# Diferencia y clasificación del cambio
dif <- chm3 - chm2
names(dif) <- "dif_altura"
cat_cambio <- terra::ifel(chm2 >= cfg$h_arbol & chm3 >= cfg$h_arbol, 1,
              terra::ifel(chm2 >= cfg$h_arbol & chm3 <  cfg$h_baja,  2,
              terra::ifel(chm2 <  cfg$h_baja  & chm3 >= cfg$h_arbol, 3,
              terra::ifel(chm2 <  cfg$h_baja  & chm3 <  cfg$h_baja,  4, 0))))
names(cat_cambio) <- "cambio"
etiquetas <- c("0" = "transición/otros", "1" = "arbolado continuo", "2" = "corta",
               "3" = "nuevo arbolado / rebrote", "4" = "sin arbolado")

dud_c <- alinear(dudoso, chm3, "near")
tasa  <- terra::ifel(cat_cambio == 1 & dud_c != 1, dif / interv, NA)
names(tasa) <- "tasa_m_anio"
terra::writeRaster(dif, salida("dif_chm_cob3_menos_cob2.tif"), overwrite = TRUE)
terra::writeRaster(cat_cambio, salida("cambio_categorias.tif"), overwrite = TRUE, datatype = "INT1U")
terra::writeRaster(tasa, salida("tasa_crecimiento_m_anio.tif"), overwrite = TRUE)

# Estadísticas dentro de la zona de estudio
fr <- terra::freq(cat_cambio)
fr$ha <- round(fr$count * cfg$res_chm^2 / 1e4, 1)
log_msg("\nSuperficie por tipo de cambio:")
for (i in seq_len(nrow(fr))) {
  log_msg("   ", etiquetas[as.character(fr$value[i])], ": ", fr$ha[i], " ha")
}
vt <- terra::values(tasa, na.rm = TRUE)
if (length(vt)) {
  q <- quantile(vt, c(0.05, 0.25, 0.5, 0.75, 0.95))
  log_msg("\nCrecimiento en altura del arbolado continuo (por píxel, sin suelo dudoso):")
  log_msg("   mediana ", round(q[3], 2), " m/año | P25-P75: ", round(q[2], 2), " a ", round(q[4], 2),
          " | P5-P95: ", round(q[1], 2), " a ", round(q[5], 2))
}
write.csv(data.frame(categoria = etiquetas[as.character(fr$value)], ha = fr$ha),
          salida("resumen_cambio.csv"), row.names = FALSE)

# ---- 8. Figuras ----------------------------------------------------
lim_h <- max(30, terra::global(chm3, "max", na.rm = TRUE)[1, 1])
guardar_png("chm_ambas_fechas.png", {
  par(mfrow = c(1, 2))
  terra::plot(chm2, range = c(0, lim_h), col = hcl.colors(50, "YlGn", rev = TRUE), main = "CHM 2ª cobertura (m)")
  terra::plot(chm3, range = c(0, lim_h), col = hcl.colors(50, "YlGn", rev = TRUE), main = "CHM 3ª cobertura (m)")
}, ancho = 2400, alto = 1100)
guardar_png("dif_chm.png", {
  terra::plot(terra::clamp(dif, -15, 15, values = TRUE), range = c(-15, 15),
              col = hcl.colors(50, "RdBu", rev = FALSE), main = "Diferencia de altura cob3 - cob2 (m)")
  terra::plot(v_aoi, add = TRUE, border = "black")
})
guardar_png("cambio_categorias.png", {
  terra::plot(cat_cambio, type = "classes", levels = unname(etiquetas),
              col = c("grey80", "forestgreen", "firebrick", "gold", "white"),
              main = "Tipo de cambio entre vuelos")
  terra::plot(v_aoi, add = TRUE, border = "black")
})
if (length(vt)) guardar_png("histograma_tasa.png", {
  lim <- quantile(vt, c(0.01, 0.99))
  hist(vt[vt >= lim[1] & vt <= lim[2]], breaks = 100, col = "grey60", border = NA,
       main = "Crecimiento en altura del arbolado continuo", xlab = "m/año")
  abline(v = median(vt), col = "firebrick", lwd = 2)
}, ancho = 1400, alto = 1000)

log_msg("\nResultados en: ", normalizePath(cfg$dir_salida))
plan(sequential)

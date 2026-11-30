# =====================================================================
# 01_control_calidad.R
# Control de calidad de las coberturas LiDAR PNOA (2ª y 3ª) antes del
# análisis de crecimiento.
#
# Qué comprueba:
#   1. Ficheros, nº de puntos y densidad por tesela
#   2. Sistema de referencia (y que coincida entre coberturas)
#   3. Fechas reales de vuelo (a partir del GPS time de los puntos)
#   4. Clases presentes (suelo, vegetación...)
#   5. Desfase vertical entre coberturas usando solo puntos de suelo
#      (detecta alturas ortométricas vs elipsoidales y errores de co-registro)
#   6. Mapas de densidad de pulsos y de cobertura sobre la zona de estudio
#
# Salidas en cfg$dir_salida: informe_control.txt, CSV por tesela,
# rásters .tif y figuras .png
# =====================================================================

# ---- 0. Configuración (EDITA AQUÍ) ----------------------------------
cfg <- list(
  dir_cob2       = "datos/lidar/cob2",   # carpeta con los .laz de la 2ª cobertura
  dir_cob3       = "datos/lidar/cob3",   # carpeta con los .laz de la 3ª cobertura
  patron_cob2    = "IRC",                # usa solo ficheros cuyo nombre contenga esto ("" = todos)
  patron_cob3    = "",                   # (la 2ª cobertura viene duplicada en -RGB e -IRC)
  epsg_cob2      = 25830,                # EPSG a asignar si los ficheros no lo traen (NULL = no tocar)
  epsg_cob3      = NULL,
  aoi            = "datos/aoi/Parcela_bosque.shp",  # zona de estudio (NULL si no hay)
  dir_salida     = "salidas/01_control",
  epsg_esperado  = 25830,                # ETRS89 / UTM 30N (Cantabria)
  res_densidad   = 10,                   # m, celda de los mapas de densidad
  res_suelo      = 10,                   # m, celda para comparar el suelo
  mapas_densidad = TRUE,                 # lee todos los puntos: más lento
  teselas_muestra = 6,                   # teselas muestreadas para fechas/clases
  fraccion_muestra = 0.02,               # fracción de puntos leída en la muestra
  n_hilos        = 2                     # procesos en paralelo
)

# Si se ejecuta desde ejecutar.R, la configuración de la zona sustituye a la de arriba
if (exists("aplicar_config")) cfg <- aplicar_config(cfg, "s01")

# ---- 1. Paquetes ----------------------------------------------------
pkgs  <- c("lidR", "sf", "terra", "future")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) install.packages(faltan)
suppressPackageStartupMessages({
  library(lidR); library(sf); library(terra); library(future)
})
if (cfg$n_hilos > 1) plan(multisession, workers = cfg$n_hilos) else plan(sequential)

dir.create(cfg$dir_salida, recursive = TRUE, showWarnings = FALSE)
informe <- file.path(cfg$dir_salida, "informe_control.txt")
cat("", file = informe)
log_msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = informe, append = TRUE)
}
salida <- function(nombre) file.path(cfg$dir_salida, nombre)

log_msg("CONTROL DE CALIDAD LiDAR - ", format(Sys.time(), "%Y-%m-%d %H:%M"))
log_msg(strrep("=", 70))

# ---- 2. Utilidades --------------------------------------------------
leer_cobertura <- function(dir, patron = "") {
  ficheros <- list.files(dir, pattern = "\\.(laz|las)$",
                         full.names = TRUE, ignore.case = TRUE)
  if (nzchar(patron)) ficheros <- ficheros[grepl(patron, basename(ficheros), fixed = TRUE)]
  if (!length(ficheros)) stop("No hay ficheros .laz/.las en: ", dir,
                              if (nzchar(patron)) paste0(" que contengan '", patron, "'"))
  # Aviso si hay teselas repetidas (mismo código XXX-YYYY en el nombre)
  codigos <- regmatches(basename(ficheros), regexpr("[0-9]{3}-[0-9]{4}", basename(ficheros)))
  if (any(duplicated(codigos))) {
    log_msg("AVISO: teselas repetidas: ", paste(unique(codigos[duplicated(codigos)]), collapse = ", "),
            ". Usa 'patron_*' en cfg para quedarte con una versión.")
  }
  readLAScatalog(ficheros, progress = FALSE)
}

fmt_n <- function(x) format(x, big.mark = ".", decimal.mark = ",", scientific = FALSE)

columna <- function(d, nombre) if (nombre %in% names(d)) d[[nombre]] else NA

# GPS time ajustado (estándar LAS) -> fecha. Si son "segundos de semana GPS"
# no se puede saber la fecha y devuelve NA.
gps_a_fecha <- function(t) {
  t <- t[is.finite(t)]
  if (!length(t)) return(as.Date(NA))
  if (min(t) >= 0 && max(t) <= 604800) return(as.Date(NA))
  as.Date(as.POSIXct(t + 1e9, origin = "1980-01-06", tz = "UTC"))
}

# Muestra unas pocas teselas repartidas para fechas, clases y retornos
muestrear <- function(ctg, n_tiles, frac) {
  fs  <- ctg$filename
  idx <- unique(round(seq(1, length(fs), length.out = min(length(fs), n_tiles))))
  clases <- integer(0)
  filas <- lapply(fs[idx], function(f) {
    las <- readLAS(f, select = "xyzrnct",
                   filter = paste("-keep_random_fraction", frac))
    if (is.empty(las)) return(NULL)
    clases <<- c(clases, las$Classification)
    fechas <- gps_a_fecha(las$gpstime)
    data.frame(
      fichero        = basename(f),
      puntos_muestra = npoints(las),
      fecha_min      = as.character(suppressWarnings(min(fechas, na.rm = TRUE))),
      fecha_max      = as.character(suppressWarnings(max(fechas, na.rm = TRUE))),
      prop_primer_retorno = round(mean(las$ReturnNumber == 1), 3)
    )
  })
  list(tabla = do.call(rbind, filas), clases = clases)
}

resumen_teselas <- function(ctg, nombre) {
  d    <- sf::st_drop_geometry(ctg@data)
  n    <- columna(d, "Number.of.point.records")
  n1   <- columna(d, "Number.of.1st.return")
  area <- (d$Max.X - d$Min.X) * (d$Max.Y - d$Min.Y)
  data.frame(
    cobertura   = nombre,
    fichero     = basename(d$filename),
    version_las = paste0(columna(d, "Version.Major"), ".", columna(d, "Version.Minor")),
    formato_pto = columna(d, "Point.Data.Format.ID"),
    n_puntos    = n,
    area_m2     = round(area),
    dens_total  = round(n / area, 2),
    dens_1er_retorno_cabecera = ifelse(is.na(n1) | n1 == 0, NA, round(n1 / area, 2)),
    z_min = round(d$Min.Z, 1),
    z_max = round(d$Max.Z, 1)
  )
}

analizar_cobertura <- function(dir, nombre, patron = "", epsg_forzar = NULL) {
  log_msg("\n### ", nombre, "  (", dir, ")")
  ctg <- leer_cobertura(dir, patron)
  epsg <- suppressWarnings(sf::st_crs(ctg)$epsg)
  log_msg("Teselas: ", length(ctg$filename),
          " | EPSG en cabeceras: ", ifelse(is.na(epsg), "desconocido/inconsistente", epsg))
  if (!is.null(epsg_forzar) && (is.na(epsg) || epsg != epsg_forzar)) {
    sf::st_crs(ctg) <- epsg_forzar
    epsg <- epsg_forzar
    log_msg("CRS asignado manualmente: EPSG:", epsg_forzar)
  }

  # Chequeo general de lidR
  chk <- capture.output(las_check(ctg))
  cat(paste(chk, collapse = "\n"), "\n", file = informe, append = TRUE)

  tab <- resumen_teselas(ctg, nombre)
  m   <- muestrear(ctg, cfg$teselas_muestra, cfg$fraccion_muestra)

  # Densidad de pulsos: de la cabecera si existe; si no, estimada con la muestra
  prop1 <- mean(m$tabla$prop_primer_retorno, na.rm = TRUE)
  tab$dens_pulsos <- ifelse(is.na(tab$dens_1er_retorno_cabecera),
                            round(tab$dens_total * prop1, 2),
                            tab$dens_1er_retorno_cabecera)

  log_msg("Puntos totales: ", fmt_n(sum(tab$n_puntos, na.rm = TRUE)))
  log_msg("Densidad total (pts/m2)  - mediana: ", median(tab$dens_total, na.rm = TRUE),
          " | rango: ", min(tab$dens_total, na.rm = TRUE), "-", max(tab$dens_total, na.rm = TRUE))
  log_msg("Densidad pulsos (1er retorno, pts/m2) - mediana: ",
          median(tab$dens_pulsos, na.rm = TRUE))
  log_msg("Rango Z (m): ", min(tab$z_min, na.rm = TRUE), " a ", max(tab$z_max, na.rm = TRUE))

  fechas <- c(m$tabla$fecha_min, m$tabla$fecha_max)
  fechas <- fechas[!is.na(fechas) & is.finite(as.Date(fechas))]
  if (length(fechas)) {
    log_msg("Fechas de vuelo (muestra): ", min(fechas), " a ", max(fechas))
  } else {
    log_msg("Fechas de vuelo: no deducibles del GPS time (revisa metadatos del CNIG)")
  }

  ct <- sort(table(m$clases), decreasing = TRUE)
  log_msg("Clases en la muestra (código: % puntos):")
  for (k in names(ct)) log_msg("   ", k, ": ", round(100 * ct[[k]] / sum(ct), 1), "%")

  write.csv(tab, salida(paste0("teselas_", nombre, ".csv")), row.names = FALSE)
  write.csv(m$tabla, salida(paste0("muestra_fechas_", nombre, ".csv")), row.names = FALSE)

  list(ctg = ctg, epsg = epsg, tab = tab, muestra = m, fechas = fechas, clases = ct)
}

# ---- 3. Análisis de cada cobertura ---------------------------------
c2 <- analizar_cobertura(cfg$dir_cob2, "cob2", cfg$patron_cob2, cfg$epsg_cob2)
c3 <- analizar_cobertura(cfg$dir_cob3, "cob3", cfg$patron_cob3, cfg$epsg_cob3)

# ---- 4. Zona de estudio y mapa de cobertura -----------------------
aoi <- NULL
if (!is.null(cfg$aoi)) {
  if (!file.exists(cfg$aoi)) stop("No encuentro la zona de estudio: ", cfg$aoi)
  aoi <- sf::st_read(cfg$aoi, quiet = TRUE)
  if (is.na(sf::st_crs(aoi))) {
    log_msg("AVISO: la zona de estudio no tiene CRS (¿falta el .prj?). Se asume EPSG:", cfg$epsg_esperado)
    aoi <- sf::st_set_crs(aoi, cfg$epsg_esperado)
  }
  if (!is.na(c3$epsg)) aoi <- sf::st_transform(aoi, c3$epsg)
  log_msg("\nZona de estudio: ", basename(cfg$aoi), " | ",
          round(as.numeric(sum(sf::st_area(aoi))) / 1e6, 2), " km2")
}

huella3 <- sf::st_geometry(c3$ctg@data)
huella2 <- sf::st_geometry(c2$ctg@data)
huella2 <- sf::st_set_crs(huella2, NA)
huella2 <- sf::st_set_crs(huella2, sf::st_crs(huella3))   # misma referencia que cob3
if (!is.null(aoi)) aoi <- sf::st_transform(aoi, sf::st_crs(huella3))

png(salida("mapa_cobertura.png"), width = 1600, height = 1400, res = 150)
tryCatch({
  plot(sf::st_union(c(huella2, huella3)), border = NA, main = "Teselas LiDAR",
       axes = TRUE)
  plot(huella2, border = "steelblue", lwd = 2, add = TRUE)
  plot(huella3, border = "firebrick", lwd = 1, lty = 2, add = TRUE)
  if (!is.null(aoi)) plot(sf::st_geometry(aoi), border = "darkgreen", lwd = 3, add = TRUE)
  legend("topright", legend = c("2ª cobertura", "3ª cobertura", "Zona de estudio"),
         col = c("steelblue", "firebrick", "darkgreen"), lty = c(1, 2, 1), lwd = c(2, 1, 3))
}, error = function(e) log_msg("AVISO: no se pudo dibujar el mapa de cobertura: ", conditionMessage(e)),
finally = dev.off())

solape <- sf::st_intersection(sf::st_union(huella2), sf::st_union(huella3))
log_msg("\nSuperficie cob2: ", round(as.numeric(sf::st_area(sf::st_union(huella2))) / 1e6, 1), " km2",
        " | cob3: ", round(as.numeric(sf::st_area(sf::st_union(huella3))) / 1e6, 1), " km2",
        " | común: ", round(as.numeric(sum(sf::st_area(solape))) / 1e6, 1), " km2")

if (!is.null(aoi)) {
  a_aoi <- as.numeric(sum(sf::st_area(aoi)))
  cubre <- function(h) {
    inter <- sf::st_intersection(sf::st_union(sf::st_geometry(aoi)), sf::st_union(h))
    round(100 * as.numeric(sum(sf::st_area(inter))) / a_aoi, 1)
  }
  log_msg("\nZona de estudio cubierta por cob2: ", cubre(huella2), "% | por cob3: ", cubre(huella3), "%")
}

# ---- 5. Mapas de densidad de pulsos -------------------------------
if (cfg$mapas_densidad) {
  log_msg("\n### Mapas de densidad de pulsos (", cfg$res_densidad, " m)")
  for (cob in list(list(c2, "cob2"), list(c3, "cob3"))) {
    ctg <- cob[[1]]$ctg
    opt_filter(ctg)       <- "-keep_first"
    opt_chunk_buffer(ctg) <- 0
    opt_progress(ctg)     <- FALSE
    dens <- rasterize_density(ctg, res = cfg$res_densidad)
    if (!is.na(cob[[1]]$epsg)) terra::crs(dens) <- paste0("EPSG:", cob[[1]]$epsg)
    terra::writeRaster(dens, salida(paste0("densidad_pulsos_", cob[[2]], ".tif")), overwrite = TRUE)
    v <- terra::values(dens, na.rm = TRUE)
    v <- v[v > 0]
    log_msg(cob[[2]], ": mediana ", round(median(v), 2), " pulsos/m2 | ",
            "celdas < 1: ", round(100 * mean(v < 1), 1), "% | ",
            "celdas < 2: ", round(100 * mean(v < 2), 1), "% | ",
            "celdas < 4: ", round(100 * mean(v < 4), 1), "%")
    png(salida(paste0("densidad_pulsos_", cob[[2]], ".png")), width = 1600, height = 1400, res = 150)
    terra::plot(dens, main = paste("Densidad de pulsos -", cob[[2]], "(1er retorno/m2)"),
                range = c(0, max(8, quantile(v, 0.99))))
    dev.off()
  }
}

# ---- 6. Desfase vertical entre coberturas (solo suelo) ------------
log_msg("\n### Comparación del suelo entre coberturas (", cfg$res_suelo, " m)")
mismo_crs <- !is.na(c2$epsg) && !is.na(c3$epsg) && c2$epsg == c3$epsg
dif_med <- NA
if (!mismo_crs) {
  log_msg("AVISO: los EPSG no coinciden (", c2$epsg, " vs ", c3$epsg,
          "). Se omite la comparación hasta reproyectar.")
} else {
  suelo_med <- function(ctg) {
    opt_filter(ctg)       <- "-keep_class 2"
    opt_chunk_buffer(ctg) <- 0
    opt_progress(ctg)     <- FALSE
    pixel_metrics(ctg, ~median(Z), res = cfg$res_suelo)
  }
  s2 <- suelo_med(c2$ctg)
  s3 <- suelo_med(c3$ctg)
  terra::crs(s2) <- paste0("EPSG:", c2$epsg)
  terra::crs(s3) <- paste0("EPSG:", c3$epsg)
  ext_comun <- terra::intersect(terra::ext(s2), terra::ext(s3))
  s2c <- terra::crop(s2, ext_comun, snap = "out")
  s3c <- terra::crop(s3, ext_comun, snap = "out")
  if (!terra::compareGeom(s2c, s3c, stopOnError = FALSE)) s3c <- terra::resample(s3c, s2c, method = "near")
  dif <- s3c - s2c
  names(dif) <- "dif_suelo_cob3_menos_cob2"
  terra::writeRaster(dif, salida("dif_suelo_cob3_menos_cob2.tif"), overwrite = TRUE)

  v <- terra::values(dif, na.rm = TRUE)
  if (length(v)) {
    dif_med <- median(v)
    q <- quantile(v, c(0.05, 0.25, 0.75, 0.95))
    log_msg("Celdas comparadas: ", length(v))
    log_msg("Diferencia de suelo cob3 - cob2 (m): mediana ", round(dif_med, 3),
            " | P25-P75: ", round(q[2], 2), " a ", round(q[3], 2),
            " | P5-P95: ", round(q[1], 2), " a ", round(q[4], 2))
    png(salida("dif_suelo_histograma.png"), width = 1400, height = 1000, res = 150)
    lim <- quantile(v, c(0.01, 0.99))
    hist(v[v >= lim[1] & v <= lim[2]], breaks = 100, col = "grey70", border = NA,
         main = "Diferencia de cota del suelo (cob3 - cob2)", xlab = "m")
    abline(v = dif_med, col = "firebrick", lwd = 2)
    dev.off()
    png(salida("dif_suelo_mapa.png"), width = 1600, height = 1400, res = 150)
    terra::plot(terra::clamp(dif, -1, 1), main = "Diferencia de suelo cob3 - cob2 (m, recortada a ±1)",
                col = hcl.colors(50, "RdBu", rev = TRUE))
    dev.off()
  } else {
    log_msg("AVISO: no hay solape de suelo entre coberturas.")
  }
}

# ---- 7. Diagnóstico ------------------------------------------------
log_msg("\n", strrep("=", 70))
log_msg("DIAGNÓSTICO")
log_msg(strrep("=", 70))

ok <- function(cond, si, no) log_msg(if (isTRUE(cond)) paste("[OK]   ", si) else paste("[AVISO]", no))

ok(mismo_crs && c3$epsg == cfg$epsg_esperado,
   paste0("Ambas coberturas en EPSG:", cfg$epsg_esperado),
   paste0("Sistemas de referencia: cob2=", c2$epsg, ", cob3=", c3$epsg,
          " (esperado ", cfg$epsg_esperado, "). Habrá que reproyectar/asignar CRS."))

d2 <- median(c2$tab$dens_pulsos, na.rm = TRUE)
d3 <- median(c3$tab$dens_pulsos, na.rm = TRUE)
ok(d3 >= 4, paste0("cob3 con densidad alta (", d3, " pulsos/m2): apta para análisis por árbol"),
   paste0("cob3 con densidad baja (", d3, " pulsos/m2): revisar"))
if (!is.na(d2)) {
  if (d2 >= 2) log_msg("[OK]    cob2 con ", d2, " pulsos/m2: análisis por árbol posible (con más error)")
  else if (d2 >= 1) log_msg("[AVISO] cob2 con ", d2, " pulsos/m2: por árbol solo en árboles grandes; fiable por rodal/celda")
  else log_msg("[AVISO] cob2 con ", d2, " pulsos/m2: insuficiente por árbol; usar análisis por celda")
}

if (length(c2$fechas) && length(c3$fechas)) {
  mitad <- function(f) mean(as.Date(range(f)))
  anios <- as.numeric(mitad(c3$fechas) - mitad(c2$fechas)) / 365.25
  log_msg("[INFO]  Intervalo aproximado entre vuelos: ", round(anios, 1), " años")
} else {
  log_msg("[AVISO] Falta la fecha de alguna cobertura: búscala en los metadatos del CNIG")
}

ok("2" %in% names(c2$clases) && "2" %in% names(c3$clases),
   "Ambas coberturas tienen suelo clasificado (clase 2)",
   "Falta suelo clasificado (clase 2) en alguna cobertura")
veg <- c("3", "4", "5")
ok(any(veg %in% names(c2$clases)) && any(veg %in% names(c3$clases)),
   "Ambas coberturas tienen vegetación clasificada (clases 3-5)",
   "Alguna cobertura no tiene vegetación clasificada (3-5): usaremos 'todo lo que no es suelo'")

if (!is.na(dif_med)) {
  if (abs(dif_med) > 20) {
    log_msg("[AVISO] Desfase de suelo de ", round(dif_med, 1),
            " m: casi seguro una cobertura en alturas elipsoidales y otra en ortométricas. Hay que corregirlo.")
  } else if (abs(dif_med) > 0.10) {
    log_msg("[AVISO] Desfase de suelo de ", round(dif_med, 2),
            " m: habrá que corregirlo en el co-registro (es del orden del crecimiento que queremos medir).")
  } else {
    log_msg("[OK]    Desfase de suelo pequeño (", round(dif_med, 3), " m)")
  }
}

log_msg("\nResultados en: ", normalizePath(cfg$dir_salida))
plan(sequential)

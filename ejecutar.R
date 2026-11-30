# =====================================================================
# ejecutar.R
# Ejecuta el flujo completo para una zona de estudio a partir de su
# archivo de configuración (.yml):
#
#   0. 00_descargar_catastro.R   parcelas catastrales (opcional)
#   1. 01_control_calidad.R      control de calidad de las nubes LiDAR
#   2. 02_preparacion.R          recorte, co-registro, normalización, CHM
#   3. 03_altura_dominante.R     altura dominante y su crecimiento en celdas de 10 m
#   4. 04_rodales.R              rodales y crecimiento de la altura dominante
#                                (RESULTADO PRINCIPAL)
#
# Uso: pon en CONFIG el archivo de tu zona (en la carpeta config/) y
# ejecuta este script desde la carpeta del repositorio:
#   Rscript ejecutar.R        (o el botón ▶ de RStudio / VS Code)
# Las rutas de los .yml son relativas a la carpeta del repositorio.
# =====================================================================

CONFIG <- "config/config_ejemplo.yml"

# Trabaja siempre desde la carpeta donde está este script (así las rutas
# relativas de los .yml funcionan aunque VS Code tenga abierta otra carpeta)
dir_script <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
if (!is.null(dir_script)) setwd(dir_script)
cat("Carpeta de trabajo:", getwd(), "\n")

if (!requireNamespace("yaml", quietly = TRUE)) install.packages("yaml")
zona <- yaml::read_yaml(CONFIG)
if (!file.exists(zona$aoi)) stop("No encuentro la zona de estudio: ", zona$aoi)

vacio <- function(x) is.null(x) || identical(x, "") || (length(x) == 1 && is.na(x))
dir_paso <- function(n) file.path(zona$salidas, c("01_control", "02_preparacion",
                                                  "03_masa", "04_rodales")[n])

# Traduce la configuración de la zona a los parámetros de cada script.
# Solo cambia los parámetros que el script tiene; el resto se queda como está.
aplicar_config <- function(cfg, paso) {
  pon <- function(nombre, valor) if (nombre %in% names(cfg) && !is.null(valor)) cfg[[nombre]] <<- valor
  pon("aoi", zona$aoi); pon("epsg", zona$epsg); pon("epsg_esperado", zona$epsg)
  pon("n_hilos", zona$n_hilos); pon("rehacer", isTRUE(zona$rehacer))
  pon("dir_cob2", zona$lidar_antigua$carpeta);  pon("patron_cob2", zona$lidar_antigua$patron)
  pon("dir_cob3", zona$lidar_reciente$carpeta); pon("patron_cob3", zona$lidar_reciente$patron)
  if ("epsg_cob2" %in% names(cfg))
    cfg$epsg_cob2 <- if (isTRUE(zona$lidar_antigua$asignar_crs)) zona$epsg else NULL
  if ("epsg_cob3" %in% names(cfg))
    cfg$epsg_cob3 <- if (isTRUE(zona$lidar_reciente$asignar_crs)) zona$epsg else NULL
  parc <- if (vacio(zona$parcelas)) NULL else zona$parcelas
  if ("parcelas" %in% names(cfg)) cfg["parcelas"] <- list(parc)
  if ("rodales"  %in% names(cfg)) cfg["rodales"]  <- list(parc)
  campo <- if (vacio(zona$campo_parcela)) NULL else zona$campo_parcela
  if ("campo_parcela" %in% names(cfg)) cfg["campo_parcela"] <- list(campo)
  if ("campo_rodal"   %in% names(cfg)) cfg["campo_rodal"]   <- list(campo)
  pon("dir_prep", dir_paso(2)); pon("dir_masa", dir_paso(3))
  if (paso == "s00" && !is.null(parc)) cfg$salida <- parc
  if (paso %in% c("s01", "s02", "s03", "s04"))
    cfg$dir_salida <- dir_paso(as.integer(substr(paso, 3, 3)))
  cfg
}

scripts <- c("0" = "00_descargar_catastro.R", "1" = "01_control_calidad.R",
             "2" = "02_preparacion.R", "3" = "03_altura_dominante.R",
             "4" = "04_rodales.R")
pasos <- as.character(zona$pasos)
if (isTRUE(zona$descargar_catastro) && !"0" %in% pasos) pasos <- c("0", pasos)
if ("0" %in% pasos && vacio(zona$parcelas)) {
  zona$parcelas <- "datos/rodales/parcelas_catastro.gpkg"
  zona$campo_parcela <- "localId"
}

cat("\n######## ZONA:", zona$zona, "########\n")
cat("Configuración:", CONFIG, "| salidas:", zona$salidas, "\n")
t0 <- Sys.time()
for (k in sort(pasos)) {
  cat("\n======== PASO", k, ":", scripts[[k]], "========\n")
  t_paso <- Sys.time()
  source(scripts[[k]], encoding = "UTF-8", local = new.env())
  cat(sprintf("-------- paso %s terminado en %.0f min --------\n", k,
              as.numeric(difftime(Sys.time(), t_paso, units = "mins"))))
  gc(verbose = FALSE)
}
cat(sprintf("\n######## TODO TERMINADO en %.0f min. Resultado principal: %s ########\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            file.path(dir_paso(4), "rodales_lidar.gpkg")))

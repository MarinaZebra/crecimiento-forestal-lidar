# Crecimiento de la altura dominante con LiDAR del PNOA

Scripts de R para medir el **crecimiento de la altura dominante** de masas
forestales a partir de dos vuelos LiDAR del PNOA (p. ej. 2ª y 3ª cobertura) y
resumirlo por **rodales** delimitados automáticamente.

El cálculo se hace por masa, en celdas de 10 × 10 m, sin detectar árboles
individuales, así que no depende de la especie ni de parámetros de copa.
Se ha probado en un eucaliptal de la Sierra del Ibío (Cantabria) y en el pinar
de Valsaín (Segovia).

## Método

1. **Control de calidad** de las dos nubes: densidad, sistema de referencia,
   fechas de vuelo, clases y desfase vertical del suelo entre vuelos.
2. **Preparación**: recorte a la zona, limpieza, co-registro vertical
   (estimado solo en terreno abierto, llano y estable), normalización de las
   dos fechas con un mismo MDT y modelo de altura de copa (CHM, 0,5 m) de cada
   fecha. El intervalo real entre vuelos se calcula a partir del GPS time de
   los puntos.
3. **Altura dominante por celda**: la zona se divide en celdas de 10 × 10 m
   (100 por hectárea). En cada celda, el percentil 99 del CHM representa a su
   árbol dominante, lo que equivale al criterio de Assmann (100 árboles
   dominantes por hectárea). El crecimiento es el cambio de esa altura entre
   vuelos dividido por el intervalo real. Cada celda se clasifica como
   *continuo*, *nuevo arbolado*, *corta*, *pérdida de altura*, *sin arbolado* o
   *atípico*; solo las *continuo* entran en el crecimiento.
4. **Rodales**: la zona se divide en manchas homogéneas por tipo de masa
   (corta, sin arbolado, regenerado / plantación nueva, arbolado por clase de
   altura dominante), opcionalmente dentro de los límites de las parcelas
   catastrales, con una superficie mínima de 0,5 ha. Para cada rodal se da el
   crecimiento medio de la altura dominante y su intervalo de confianza.

## Requisitos

- **R ≥ 4.3**. Los paquetes que faltan se instalan solos la primera vez:
  `lidR`, `terra`, `sf`, `data.table`, `future`, `yaml` y, solo para el paso 0
  (descarga del Catastro), `CatastRo`.
- Unos **8 GB de RAM** para una zona de unos 6 km². Con poca memoria, pon
  `n_hilos: 1` en la configuración y cierra otros programas (navegador, QGIS).
- Tiempos orientativos en un portátil de 2018 con 8 GB de RAM y una zona de
  6 km²: paso 1 ≈ 10–30 min; paso 2 ≈ 20 min – 2 h la primera vez; pasos 3 y 4,
  pocos minutos.

## Preparar los datos

Los datos no forman parte del repositorio (la carpeta `datos/` está en
`.gitignore`). Para cada zona crea esta estructura:

```
datos/
└── mizona/
    ├── aoi/
    │   └── zona_estudio.shp     (+ .shx, .dbf, .prj)   polígono de la zona de estudio
    ├── lidar/
    │   ├── cob2/                .laz del vuelo antiguo
    │   └── cob3/                .laz del vuelo reciente
    └── rodales/                 (opcional) parcelas catastrales
```

- **Nubes LiDAR**: descárgalas del Centro de Descargas del CNIG (producto
  "LiDAR"), las teselas que cubren la zona en las dos coberturas. La 2ª cobertura
  suele venir duplicada en versiones `-RGB` e `-IRC`: basta con una (por defecto
  se usa `patron: "IRC"`).
- **Zona de estudio**: un polígono en `.shp` o `.gpkg`, preferiblemente en el
  mismo sistema de referencia que el LiDAR (ETRS89 / UTM).
- **Parcelas catastrales** (opcional): pueden descargarse automáticamente con el
  paso 0 (ver `config/config_ejemplo.yml`). No funciona en País Vasco ni Navarra.

## Cómo ejecutarlo

1. Copia `config/config_ejemplo.yml` como `config/config_mizona.yml` y cambia
   las rutas, el EPSG y la carpeta de `salidas`. Los archivos
   `config/config_ibio.yml` y `config/config_valsain.yml` son ejemplos reales.
2. En `ejecutar.R` pon `CONFIG <- "config/config_mizona.yml"`.
3. Desde la carpeta del repositorio:

   ```
   Rscript ejecutar.R
   ```

   o abre `ejecutar.R` en RStudio / VS Code y ejecútalo entero.
4. Revisa `salidas/mizona/01_control/informe_control.txt` (densidad, fechas,
   desfase vertical) antes de dar por buenos los resultados.

Los pasos 1 y 2 reutilizan lo ya calculado si vuelves a ejecutar; para
repetirlos desde cero pon `rehacer: true`. Con `pasos: [3, 4]` se rehacen solo
la altura dominante y los rodales, a partir de las salidas del paso 2.

## Resultados

Todo se guarda en la carpeta `salidas` indicada en la configuración, con una
subcarpeta por paso:

| Carpeta | Contenido principal |
|---|---|
| `01_control/` | `informe_control.txt`, CSV por tesela, mapas de cobertura y densidad |
| `02_preparacion/` | `chm_cob2.tif`, `chm_cob3.tif`, `intervalo_anios.tif`, `mdt_comun.tif`, `informe_preparacion.txt` |
| `03_masa/` | `celdas_masa.tif`, `informe_masa.txt`, `crecimiento_por_clase_altura.csv`, mapas e histogramas |
| `04_rodales/` | **`rodales_lidar.gpkg`** (resultado principal), `rodales_lidar.csv`, `resumen_por_tipo.csv`, `tipo_masa_20m.tif`, `informe_rodales.txt`, mapas |

**`04_rodales/rodales_lidar.gpkg`**: un polígono por rodal con

| Campo | Qué es |
|---|---|
| `tipo` | corta reciente, sin arbolado, regenerado / plantación nueva, arbolado por clase de altura dominante |
| `h_dom_antes`, `h_dom_2023` | altura dominante en cada vuelo, m |
| `crec_dom`, `ic95_dom` | **crecimiento de la altura dominante (m/año)** y su intervalo de confianza al 95 % |
| `crec_mediana` | mediana del crecimiento de las celdas del rodal, m/año |
| `crec_fiable` | TRUE si hay ≥ 10 celdas "continuo" y el IC95 es ≤ 0,05 m/año o ≤ 25 % del crecimiento |
| `ritmo_nuevos` | en arbolado nuevo, altura actual / años (m/año, mínimo) |
| `pct_continuo`, `pct_nuevo`, `pct_corta`, `pct_perdida` | % de la superficie del rodal en cada estado |
| `cubierta_pct` | fracción de cabida cubierta (arbolado > 5 m) |
| `parcela` | referencia catastral (si se usan parcelas) |
| `area_ha` | superficie del rodal, ha |

**`03_masa/celdas_masa.tif`**: resultados por celda de 10 m, con las capas
`h_dom_antes`, `h_dom_reciente`, `cambio_m`, `crec_m_anio`, `intervalo_anios`,
`cubierta` y `estado`.

### Ejemplos

Crecimiento de la altura dominante en las celdas "continuo" de las dos zonas
de prueba:

| Zona | Superficie | Mediana (m/año) | P25–P75 | Rodales | Con crecimiento fiable |
|---|---|---|---|---|---|
| Sierra del Ibío (eucaliptal) | 615 ha | 1,12 | 0,56 – 1,74 | 127 | 101 (91 % de la superficie) |
| Valsaín (*Pinus sylvestris*) | 173 ha | 0,06 | 0,03 – 0,13 | 30 | 26 (98 % de la superficie) |

## Limitaciones conocidas

- Necesita dos vuelos con densidad suficiente (≥ 2–4 pulsos/m²).
- Los errores del suelo bajo el arbolado se cancelan porque ambas fechas se
  normalizan con el mismo MDT; aun así, conviene revisar el desfase vertical
  en el informe del paso 1.
- Cables, niebla u otros objetos aéreos pueden dar falsas "pérdidas de altura";
  quedan marcados como tales y no entran en el crecimiento.
- Sin la edad de la masa no se calcula índice de calidad de estación.

## Licencia

[MIT](LICENSE)

# Cruce de tamaño finito en la fragmentación del bosque amazónico

Scripts de Miguel para el proyecto final: buscar un umbral de percolación efectivo en los datos de
Hansen Global Forest Change (v1.13) con dos estimadores de tamaño finito, y probar si su ausencia se
debe a correlaciones espaciales. Usan los mismos criterios que `main.py` de Santiago:

- **bosque** = `treecover2000 > treshold` y no perdido hasta ese año (`not 1 <= lossyear <= year`), solo sobre tierra (`datamask == 1`);
- **clusters** con vecindad de 4 (`cc3d.connected_components(..., connectivity=4)`);
- umbral de dosel `treshold = 30` (también se corrió 70 para comparar).

Todo se corre **desde la raíz del repositorio** con `python -m miguel.<script>` y todas las rutas son relativas a esa raíz.

## Scripts

| Script | Qué hace | Produce (en `miguel/results/`) |
|---|---|---|
| `styles.py` | Estilo común de las gráficas: `paper_style()` | — |
| `smax_sim.py` | Validación: percolación de sitio aleatoria 2D, R = ⟨S_max⟩²/⟨S_max²⟩ para L = 32…512 alrededor de p_c | `smax_sim.csv` |
| `smax_plot.py` | Gráficas de la validación: cruce de R, ⟨S_max⟩ ~ L^D, colapso con 1/ν = 3/4 | `smax_R_vs_p.svg`, `smax_vs_L.svg`, `smax_collapse.svg` |
| `smax_data.py` | Datos reales: ventanas L×L (L = 64…1024) de cada tile y año; p, S_max, cruce vertical y homogeneidad (`p_sub_std`) de las ventanas con 0.3 ≤ p ≤ 0.9, más el histograma de p de todas | `smax_data_th{T}.csv`, `p_hist_th{T}.csv` |
| `smax_data_plot.py` | Mapa de p con las cajas amazónicas, histogramas de p y cruce de R y Π por región, con jackknife por bloques espaciales y filtros `_homog` y `_nowater` | `pmap_boxes_th{T}.svg`, `p_hist_L256_th{T}.svg`, `crossing_{región}{filtro}_th{T}.csv` y `.svg` |
| `correlation.py` | Función de correlación de dos puntos C(r) del bosque (FFT, bloques de 4096² sin agua, jackknife) y ajuste C(r) ~ r^(-a) | `correlation_0N70W_th{T}.csv`, `_fit.csv`, `.svg` |
| `final_map.py` | Busca la ventana de 1°×1° con más pérdida en el arco colombiano; mapa 2000 / 2025 / año de pérdida | `final/final_map_th30.*`, `final/map_window_th30.csv` |
| `final_p_years.py` | Fracción de bosque p contra año para cada tile y para la ventana de `final_map.py` | `final/final_p_years_th30.*` |
| `final_R.py` | R y Π contra p: percolación aleatoria (simulada sobre los mismos bines de p) y datos de 0N70W, en figuras separadas con los mismos ejes | `final/final_{R,Pi}_{sim,data}_th30.*`, `final/synthetic_R_Pi.csv` (caché) |
| `final_R_homog.py` | R contra p en 0N70W con el 25 % de ventanas más homogéneas | `final/final_R_homog_th30.*` |
| `final_corr.py` | C(r) en log-log con el ajuste y la referencia r^(-3/2) | `final/final_corr_th30.*` |

Las figuras de `results/final/` están en SVG y en PDF (fuentes TrueType incrustadas, listas para beamer con XeLaTeX).

## Requisitos

- Python ≥ 3.10 (probado con 3.12) y los paquetes de `packages.pip` del repositorio:
  `pip install -r packages.pip`. Ya incluye todo lo que usan estos scripts: `connected-components-3d` (`cc3d`),
  `tifffile`, `imagecodecs` (necesario para leer los .tif comprimidos con LZW), `numpy`, `pandas` y `matplotlib`.
- RAM: los tiles se leen por franjas, nunca completos. `correlation.py` es el que más usa: ~2.9 GB
  (FFT de 8192²); el resto, alrededor de 1 GB o menos. Con 8 GB alcanza.
- Disco: ~2 GB para los 12 archivos .tif.

## Datos

Hansen Global Forest Change 2025 v1.13, tiles de 10°×10° nombrados por su esquina superior izquierda.
Se necesitan tres capas por tile, guardadas con nombre corto en `data/{tile}/`:

| Capa de Hansen | Archivo en `data/{tile}/` |
|---|---|
| `treecover2000` | `2000.tif` |
| `lossyear` | `loss.tif` |
| `datamask` | `mask.tif` |

| Carpeta | Tile de Hansen | Región | Uso |
|---|---|---|---|
| `data/0N70W` | `00N_070W` | Amazonía de Brasil | región principal |
| `data/0N80W` | `00N_080W` | Ecuador y Perú amazónicos | región extra |
| `data/10N80W` | `10N_080W` | Colombia (arco de deforestación) | región extra, mapa final |
| `data/10N70W` | `10N_070W` | Venezuela y Guayanas (mucha sabana) | solo contexto en el mapa de `smax_data_plot.py` |

`data/10N80W` no existe en el repositorio; hay que crearla. Comandos de descarga (desde la raíz):

```bash
URL=https://storage.googleapis.com/earthenginepartners-hansen/GFC-2025-v1.13
for pair in 0N70W:00N_070W 0N80W:00N_080W 10N80W:10N_080W 10N70W:10N_070W; do
    dir=${pair%%:*}; tile=${pair##*:}
    mkdir -p data/$dir
    wget -nc -O data/$dir/2000.tif "$URL/Hansen_GFC-2025-v1.13_treecover2000_$tile.tif"
    wget -nc -O data/$dir/loss.tif "$URL/Hansen_GFC-2025-v1.13_lossyear_$tile.tif"
    wget -nc -O data/$dir/mask.tif "$URL/Hansen_GFC-2025-v1.13_datamask_$tile.tif"
done
```

Si los .tif ya están en otra carpeta, basta con enlaces simbólicos (`ln -s`) con esos nombres. Los `*.tif` están en el `.gitignore` del repositorio.

## Orden para correr todo

Desde la raíz del repositorio (tiempos en un portátil con WSL):

| Paso | Comando | Tiempo | Necesita |
|---|---|---|---|
| 1 | `python -m miguel.smax_sim` | ~2.5 min | — |
| 2 | `python -m miguel.smax_plot` | segundos | paso 1 |
| 3 | `python -m miguel.smax_data` | ~7 min | datos |
| 4 | `python -m miguel.smax_data_plot` | ~30 s | paso 3 |
| 5 | `python -m miguel.correlation` | ~2.5 min | datos |
| 6 | `python -m miguel.final_map` | ~5 s | datos |
| 7 | `python -m miguel.final_p_years` | ~35 s | paso 6 |
| 8 | `python -m miguel.final_R` | ~3.5 min la primera vez (simula), segundos después | paso 4 |
| 9 | `python -m miguel.final_R_homog` | segundos | paso 4 |
| 10 | `python -m miguel.final_corr` | segundos | paso 5 |

### Archivos que no están en el repositorio

Los CSV grandes de ventanas no se suben (más de 10 MB; están en `miguel/.gitignore`):

- `results/smax_data_th30.csv` (~115 MB): se regenera con el paso 3 tal como está (`treshold = 30`).
- `results/smax_data_th70.csv` (~94 MB): paso 3 con `treshold = 70` en `smax_data.py`.

`smax_data.py` es determinista: vuelve a dar exactamente los mismos valores.

## Qué cambiar para otro análisis

Todos los parámetros están al inicio de cada script, en la sección `# -- SETTINGS`.

- **Otro umbral de dosel:** `treshold` en `smax_data.py`, `smax_data_plot.py`, `correlation.py` y los `final_*.py`.
  El umbral va en el nombre de cada archivo de resultados (`_th{treshold}`), así que los de distintos umbrales no se pisan.
- **Otra región:**
  - `smax_data.py`: `tiles` (carpetas de `data/`).
  - `smax_data_plot.py`: `boxes` (caja de cada tile en grados), `origins` (esquina superior izquierda del tile), `regions` (regiones del cruce; `"amazon"` junta las tres cajas) y `crossing_filters`.
  - `correlation.py`: `tile`. `final_map.py`: `tile`, `search_lon` y `search_lat`.
- **Otros años:** `years` en `smax_data.py` (0 = 2000, 25 = 2025) y en `correlation.py`; `map_year` y `hist_years` en `smax_data_plot.py`.
- **Tamaños de ventana:** `Ls` en `smax_data.py` (múltiplos de `stripe_height = 1024`) y `cross_Ls` en `smax_data_plot.py`.

## Resultados (umbral 30)

1. Validación: en percolación aleatoria las curvas R(p) de distintos L se cruzan en p_c = 0.5927 y colapsan con 1/ν = 3/4; ⟨S_max⟩ ~ L^1.883 (D = 91/48 ≈ 1.896) (`smax_R_vs_p.svg`, `final/final_R_sim_th30.*`).
2. El arco colombiano pierde bosque rápido: en la ventana de 1° con más pérdida (Caquetá, lon −75.2 a −74.2, lat 0.7 a 1.7) p baja de 0.82 a 0.42 y cruza p_c hacia 2016; los tiles completos bajan poco (0N70W: 0.98 → 0.92) (`final/final_map_th30.*`, `final/final_p_years_th30.*`).
3. En los datos de 0N70W no hay cruce: R baja con L en casi todo el rango de p y Π casi no depende de L; ninguno de los cambios de signo supera 2σ (`final/final_R_data_th30.*`, `final/final_Pi_data_th30.*`). Igual con umbral 70 y en las otras regiones.
4. Con el 25 % de ventanas más homogéneas casi desaparece la caída de R con L (L = 128, 256 y 512), pero las curvas tampoco se cruzan (`final/final_R_homog_th30.*`).
5. El bosque tiene correlaciones de largo alcance: C(r) ~ r^(-a) con a = 0.26 ± 0.07 (2000) y 0.28 ± 0.03 (2025), muy por debajo de 3/2, así que por el criterio de Weinrib-Halperin las correlaciones son relevantes y no se espera la universalidad de la percolación aleatoria (`final/final_corr_th30.*`).

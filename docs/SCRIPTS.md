# Documentación de los scripts

Cada script se ejecuta desde la raíz del repositorio (`python scripts/<nombre>.py`). Columnas de requisitos: **Campo** = necesita la base de datos de campo (privada, por solicitud); **Planet** = necesita una clave API de Planet en la variable `PL_API_KEY`; **Libre** = solo datos abiertos.


## 1. Datos y lotes

| Script | Qué hace | Requiere |
|---|---|---|
| `lotes.py` | Rectángulos de lote por sitio-año (PPAC 2024 con GPS real; los demás reconstruidos con el preprint, aproximados). | Libre |
| `buscar_s2.py` | Lista escenas Sentinel-2 L2A (gratis, Microsoft Planetary Computer) sobre un lote. | Libre |
| `clima_power.py` | Clima diario NASA POWER (versión inicial; reemplazada por clima_todos.py). | Libre |
| `clima_todos.py` | Clima diario NASA POWER (gratis) para los 10 sitios-año, de abril a octubre. Salida: resultados/clima_todos_power.csv | Campo |
| `inspeccion_sitio.py` | Imagen Sentinel-2 del sitio SIN y CON la grilla reconstruida del preprint, en mitad y final de cultivo. | Libre |
| `imagenes_lote_sin_grilla.py` | Dos fechas (mitad y final de cultivo) del lote, sin grilla: RGB y NDVI Sentinel-2. | Libre |
| `mapa_grilla.py` | Dibuja una grilla (GeoJSON) sobre una imagen Sentinel-2 RGB gratuita. Uso: | Libre |
| `mapa_interactivo.py` | Genera resultados/mapa_interactivo.html: grilla arrastrable sobre varios mapas base. Los datos de campo NO se incluyen; solo geometria de la grilla. | Libre |
| `fig_contexto_lotes.py` | Figura de contexto: (a) ubicacion de los 4 sitios, (b-e) lote sobre imagen aerea de alta resolucion (NAIP/Esri), con area y escala. | Libre |

## 2. Sentinel-2

| Script | Qué hace | Requiere |
|---|---|---|
| `s2_serie_completa.py` | Serie COMPLETA de la temporada (siembra -> despues de la ultima evaluacion) con Sentinel-2 L2A gratis, 12 indices, | Campo |
| `s2_serie_v2.py` | Serie COMPLETA de la temporada (siembra -> despues de la ultima evaluacion) con Sentinel-2 L2A gratis, 12 indices, | Campo |
| `s2_todos_sitios_lote.py` | Sentinel-2 (gratis) a nivel de LOTE COMPLETO para cada sitio-año: mediana y media de NDVI/NDRE dentro del rectángulo | Campo |
| `s2_vs_severidad_ppac2024.py` | PPAC 2024: indices Sentinel-2 por pixel vs severidad de tar spot (promedio por pixel). | Campo |
| `s2_objetivos_ppac2024.py` | PPAC 2024: compara que 'severidad' se relaciona mejor con Sentinel-2: dosel superior, mazorca, hoja baja o promedio de las 3. | Campo |
| `s2_celdas.py` | Sentinel-2 a nivel de CELDA de muestreo (PPAC 2024: 135 celdas GPS; RICE 2021: 153 celdas de 42.7 m). Mediana de pixeles claros por celda y fecha. | Campo |
| `s2_celdas_analisis.py` | Sentinel-2 por celda vs campo: correlacion por fecha (entre celdas), y modelos (Ridge, Random Forest, Gradient Boosting) con validacion espacial y por fecha. | Campo |
| `analisis_s2_variables.py` | Cruza la serie Sentinel-2 (12 indices, mediana y media) con TODAS las variables de campo a nivel de lote: | Campo |

## 3. PlanetScope

| Script | Qué hace | Requiere |
|---|---|---|
| `planet_pedido.py` | Pedido a Planet con control de cuota. POR DEFECTO NO PIDE NADA (modo simulación). | Planet |
| `planet_descargar_pedido.py` | Descarga (o reanuda) los archivos de un pedido Planet YA HECHO, sin crear pedidos nuevos (no gasta cuota). Uso: python planet_descargar_pedido.py ORDER_ID CARPETA LOG | Planet |
| `planet_basemap_mapa.py` | Mapa base de Planet (Basemaps API) para los lotes. Por defecto NO descarga nada: lista mosaicos y cuenta cuantos tiles se gastarian. | Planet |
| `planet_celdas.py` | PlanetScope SuperDove 8 bandas por CELDA (PPAC 2021, grilla GPS): mediana de pixeles claros (UDM2) por celda y fecha + indices. | Campo |
| `planet_celdas_analisis.py` | Fig08 (Planet vs Sentinel-2 por celda, PPAC 2021) y Fig09 (modelos por celda con Planet: Ridge, Random Forest, boosting tipo XGBoost). | Campo |
| `planet_clima_fenologia.py` | Planet + clima (NASA POWER) + fenologia, igual que con Sentinel-2. Para ANIO (2021 por defecto; 2024 cuando exista): | Campo |
| `planet_mejoras.py` | Mejoras del analisis Planet por celda: (1) heterogeneidad intra-celda (sd de pixeles 3 m), (2) deteccion temprana: predecir la severidad final | Campo |
| `calibracion_planet_s2.py` | Intercalibracion Planet SuperDove -> Sentinel-2 L2A con pares del mismo dia o de 1 dia de diferencia (PPAC 2021: 28-ago mismo dia; 04/03-ago; 16/15-ago). | Libre |

## 4. Fenología, clima y modelos

| Script | Qué hace | Requiere |
|---|---|---|
| `fenologia_s2.py` | Analisis fenologico: (1) indices S2 vs etapa de campo, (2) modelos que predicen la etapa (LOSO), (3) fenometria S2 (inicio, pico, senescencia) | Campo |
| `ml_lote_clima_s2.py` | Modelo a nivel de lote para los 10 sitios-ano: severidad (log) e incidencia ~ Sentinel-2 + clima NASA POWER + DAP. | Campo |
| `tuning_anidado.py` | Ajuste de hiperparametros con validacion ANIDADA (externa: bloques espaciales / fecha fuera; interna: GroupKFold(3) dentro del entrenamiento). | Campo |

## 5. Figuras y manuscrito

| Script | Qué hace | Requiere |
|---|---|---|
| `estilo_mdpi.py` | Estilo de figuras para Remote Sensing (MDPI): ancho de pagina completa ~17.5 cm, texto >= 7-8 pt, 300 dpi, paneles (a), (b)... | Libre |
| `fig01_area_estudio.py` | Figura 1 (estilo del script del usuario): (a) EE.UU. Albers, (b) Indiana con los 4 sitios; luego UNA COLUMNA POR LOCALIDAD: | Libre |
| `fig04_localidades.py` | Fig04 + Tabla T1: comparacion de las 4 localidades (10 sitios-ano): epidemia, cultivo (Sentinel-2) y clima (NASA POWER). Justifica el enfasis en PPAC. | Campo |
| `fig_ppac2024_paneles.py` | PPAC 2024: figuras multipanel (a, b, c...) de distribucion espacial, serie temporal (Hovmoller) y Sentinel-2. | Campo |
| `figuras_severidad_ppac2024.py` | PPAC 2024: distribucion espacial y evolucion temporal de la severidad (dosel superior E2+3 y hoja de mazorca E2). | Campo |
| `fig1_jerarquica.py` | Figura 1 jerarquica: ESTADO (a) -> CONDADOS (b-d) -> LOTES (e-t: NAIP | Planet | NDVI | NDRE de Sentinel-2). Todos los sitios y indices en una sola figura. | Libre |
| `fig1_contexto_unificada.py` | Figura 1 unificada: (a) Indiana con maiz y sitios; (b-e) lotes en NAIP; (f-i) mismos lotes en mapa base Planet. Alturas iguales, anchos segun la forma de cada lote. | Libre |
| `fig2_estilo_referencia.py` | Figura estilo 'Figure 2' del proyecto: (a) EE.UU. con Indiana (Albers), (b) sitios en Indiana, (c) lote enfatizado sobre Planet, | Libre |
| `fig_contexto_planet.py` | Figura de contexto: fila superior = NAIP (alta resolucion), fila inferior = mapa base Planet (misma temporada). Lotes y escala. | Libre |
| `fig_mapa_indiana.py` | Mapa de contexto: Indiana, condados, maiz (USDA NASS Cropland Data Layer) y los 4 sitios de estudio. | Libre |
| `gifs_readme.py` | Genera las animaciones del README (docs/img/*.gif): (1) evolución de la severidad por celda en PPAC 2024; (2) avance del cultivo (NDVI Sentinel-2) y de la epidemia en las 4 localidades. | Campo |
| `gee_mapa_contexto.py` | Mapa de contexto alternativo con Google Earth Engine (opcional; requiere cuenta y proyecto de GEE). | Campo |
| `generar_manuscrito.py` | Genera manuscrito/Manuscrito_TarSpot_RemoteSensing.docx con formato tipo MDPI Remote Sensing (borrador en español, uso académico). | Libre |
| `manuscrito_plantilla.py` | Llena la plantilla oficial de Remote Sensing (remotesensing-template.docx, con logos) con el manuscrito en español. | Libre |
| `material_suplementario.py` | Genera manuscrito/Material_suplementario_TarSpot.docx con las figuras S1-S6. | Libre |

<div align="center">

<img src="https://readme-typing-svg.demolab.com?font=Fira+Code&size=22&duration=3500&pause=800&color=2A78D6&center=true&vCenter=true&width=820&lines=Tar+spot+(Phyllachora+maydis)+en+ma%C3%ADz;Sentinel-2+%2B+PlanetScope+%2B+NASA+POWER;Fenolog%C3%ADa%2C+clima+y+aprendizaje+autom%C3%A1tico;Validaci%C3%B3n+espacial+rigurosa" alt="Tar spot con teledetección"/>

# Detección de la mancha de asfalto del maíz con Sentinel-2 y PlanetScope

![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)
![Sentinel-2](https://img.shields.io/badge/Sentinel--2-L2A%2010%20m-1baf7a)
![PlanetScope](https://img.shields.io/badge/PlanetScope-SuperDove%203%20m-eb6834)
![NASA POWER](https://img.shields.io/badge/NASA-POWER-0B3D91?logo=nasa&logoColor=white)
![scikit--learn](https://img.shields.io/badge/scikit--learn-RF%20%7C%20Boosting-F7931E?logo=scikitlearn&logoColor=white)
![Revista](https://img.shields.io/badge/Destino-Remote%20Sensing%20(MDPI)-5c6bc0)
![Datos de campo](https://img.shields.io/badge/Datos%20de%20campo-por%20solicitud-critical)

</div>

---

## 🎬 La epidemia y el cultivo en movimiento

<table>
<tr>
<td align="center"><img src="docs/img/severidad_ppac2024.gif" width="420"/><br><sub>Severidad de tar spot por celda (PPAC 2024, 135 celdas)</sub></td>
<td align="center"><img src="docs/img/ndvi_localidades.gif" width="440"/><br><sub>Avance del cultivo con Sentinel-2 en las cuatro localidades</sub></td>
</tr>
</table>

## 📈 Progreso del proyecto

| Etapa | Estado | Progreso |
|---|---|---|
| Ubicación de lotes y grillas | ✅ completo | ![](https://img.shields.io/badge/-100%25-1baf7a) |
| Serie Sentinel-2 (10 sitios-año, corrección radiométrica) | ✅ completo | ![](https://img.shields.io/badge/-100%25-1baf7a) |
| Clima NASA POWER y fenología | ✅ completo | ![](https://img.shields.io/badge/-100%25-1baf7a) |
| PlanetScope por celda (PPAC 2021, PPAC 2024, RICE 2021) | ✅ completo | ![](https://img.shields.io/badge/-100%25-1baf7a) |
| Modelos (Ridge, Random Forest, boosting) con validación anidada | ✅ completo | ![](https://img.shields.io/badge/-100%25-1baf7a) |
| Manuscrito (plantilla Remote Sensing) | 🟡 revisión del equipo | ![](https://img.shields.io/badge/-90%25-eda100) |
| Traducción al inglés y envío | ⏳ pendiente | ![](https://img.shields.io/badge/-0%25-lightgrey) |

## 🧭 Flujo de trabajo

```mermaid
flowchart LR
  A[Datos de campo<br/>severidad · incidencia · fenología] --> E
  B[Sentinel-2 L2A<br/>máscara SCL · offset −0.1] --> C[Índices<br/>NDVI · NDRE · CIre · MTCI · PSRI · NDMI]
  P[PlanetScope 8 bandas<br/>UDM2 · 3 m] --> C
  W[NASA POWER<br/>T · HR · GDD · días favorables] --> E
  C --> E[Tabla por lote y por celda<br/>mediana de píxeles claros]
  E --> M[Modelos<br/>Ridge · Random Forest · Boosting]
  M --> V[Validación agrupada<br/>sitio-año · fecha · bloques · filas]
  V --> R[Figuras · tablas · manuscrito]
```

## 🔑 Resultados principales

| Pregunta | Resultado |
|---|---|
| ¿Sentinel-2 sigue la fenología? | **Sí.** Random Forest con Sentinel-2 + grados-día: **R² = 0.96**, error 1.9 etapas (sitio-año fuera) |
| ¿Sentinel-2 (10 m) detecta la severidad? | **No.** Lote: R² ≈ 0 en sitios-año nuevos; celda: señal inconsistente |
| ¿PlanetScope (3 m) detecta la severidad? | **Sí, en epidemias intensas** (PPAC 2021): REr ρ hasta −0.46; R² = 0.22–0.23; **AUC = 0.68** |
| ¿Y en epidemias moderadas? | **No** (PPAC 2024, máx. 7 %): AUC = 0.53 |
| ¿Celdas grandes? (RICE, 42.7 m) | Planet = Sentinel-2; ambos ven **vigor previo** (predisposición), no daño |
| ¿Qué aporta el clima? | Explica **cuándo** avanza la epidemia (R² = 0.52–0.64 con fechas fuera), no **dónde** |

<details>
<summary><b>🖼️ Ver las figuras principales</b></summary>

| | |
|---|---|
| ![](resultados/figuras_publicacion/Fig01_area_estudio.png) | ![](resultados/figuras_publicacion/Fig02_cuatro_localidades.png) |
| **Fig. 1** Área de estudio | **Fig. 2** Cuatro localidades: epidemia, cultivo y clima |
| ![](resultados/figuras_publicacion/Fig07_fenologia_S2.png) | ![](resultados/figuras_publicacion/Fig08_Planet_vs_Sentinel2_celdas.png) |
| **Fig. 5** Fenología con Sentinel-2 | **Fig. 8** PlanetScope frente a Sentinel-2 por celda |
| ![](resultados/figuras_publicacion/Fig09_modelos_Planet_celda.png) | ![](resultados/figuras_publicacion/Fig11_RICE2021_Planet_vs_Sentinel2.png) |
| **Fig. 9** Modelos por celda con PlanetScope | **Fig. 11** RICE 2021 |

</details>

## 📂 Estructura

| Carpeta | Contenido |
|---|---|
| [`scripts/`](scripts/) | Todo el código. Qué hace cada script y qué requiere: **[docs/SCRIPTS.md](docs/SCRIPTS.md)** |
| [`manuscrito/`](manuscrito/) | Manuscrito (20 referencias), versión con 41 referencias y material suplementario |
| [`resultados/figuras_publicacion/`](resultados/figuras_publicacion/) | Figuras finales Fig01–Fig11 y S1–S6 |
| [`resultados/tablas/`](resultados/tablas/) | Tablas de resultados (modelos, correlaciones, calibración, fenometría) |
| `resultados/clima_todos_power.csv` | Clima diario NASA POWER de los 10 sitios-año (libre) |
| `resultados/s2_serie_v3.csv` | Serie Sentinel-2 por lote (12 índices, mediana y cuartiles) |
| [`guias/`](guias/) | Guías metodológicas G01–G06 |
| [`docs/`](docs/) | Documentación de scripts y animaciones del README |

## ♻️ Cómo reproducirlo

```bash
git clone https://github.com/jf-floresriera/advanced_remote_sensing.git
cd advanced_remote_sensing
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
bash run_all.sh            # corre todo en orden; ver comentarios del script
```

- **Paquete privado (por solicitud al equipo):** `DF_FIELD_final.csv`, `scripts/lotes.py` (polígonos de los lotes) y `grillas/` (grilla GPS y de RICE). Cópielos en las mismas rutas y `run_all.sh` reproduce todo el análisis.
- **Sin el paquete privado** se reproducen los pasos de datos abiertos (clima NASA POWER y búsqueda de escenas), y todos los resultados se pueden verificar con las tablas de `resultados/tablas/` y las figuras finales.
- **PlanetScope:** exporte su clave (`export PL_API_KEY=...`) y use `scripts/planet_pedido.py` con los identificadores de escena del manuscrito; las imágenes no se redistribuyen.

## ⚠️ Disponibilidad de los datos

> **La base de datos de campo (severidad, incidencia, fenología y coordenadas de la grilla) NO está en este repositorio.**
> Se entrega **solo por solicitud** a los integrantes del equipo de investigación.
> *The field database is not included; it is shared only on request with members of the research team.*

Las imágenes PlanetScope están bajo licencia de Planet Labs PBC y no se redistribuyen. Sentinel-2 (Copernicus/ESA), NASA POWER, USDA NASS CDL, U.S. Census y Natural Earth son de libre acceso.

## 👤 Autor

**Jesús Enrique Flores Riera** — análisis apoyado con un asistente de IA (Claude, Anthropic) para código, figuras y borradores; todo el contenido fue revisado por el autor.

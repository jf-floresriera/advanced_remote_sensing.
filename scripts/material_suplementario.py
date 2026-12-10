"""Genera manuscrito/Material_suplementario_TarSpot.docx con las figuras S1-S6."""
from docx import Document
from docx.shared import Cm, Pt
F = "resultados/figuras_publicacion/"
S = [("FigS1_Planet_deteccion_temprana_heterogeneidad.png", "Figura S1. PlanetScope en PPAC 2021: (a) detección temprana de la severidad final según los días de anticipación; (b) heterogeneidad dentro de la celda frente a la severidad; (c) varianza de la severidad explicada por la fila y la columna del ensayo."),
     ("FigS2_Planet_vs_Sentinel2_PPAC2024.png", "Figura S2. Réplica en PPAC 2024: correlación de Spearman entre índices de PlanetScope y de Sentinel-2 y la severidad entre celdas por fecha; mapas de severidad y del índice con mayor asociación."),
     ("FigS3_modelos_Planet_PPAC2024.png", "Figura S3. Réplica en PPAC 2024: modelos por celda con PlanetScope (anomalía de severidad, clasificación de celdas e importancia de variables)."),
     ("FigS4_Planet_clima_fenologia_PPAC2024.png", "Figura S4. Réplica en PPAC 2024: PlanetScope sobre la serie de Sentinel-2, clima de NASA POWER, efecto de la fila del ensayo y modelos con clima y fenología."),
     ("FigS5_calibracion_planet_s2.png", "Figura S5. Intercalibración PlanetScope SuperDove frente a Sentinel-2 L2A por banda y NDVI (PPAC 2021; píxeles claros agregados a 10 m). Línea blanca: 1:1; línea roja: ajuste lineal."),
     ("FigS6_RICE2021_modelos_Planet.png", "Figura S6. RICE 2021: modelos por celda con PlanetScope (139 celdas; anomalía de severidad dentro de la fecha, clasificación de celdas por encima de la mediana e importancia de variables).")]
d = Document(); d.styles["Normal"].font.name = "Palatino Linotype"; d.styles["Normal"].font.size = Pt(10)
d.add_heading("Material suplementario — Detección de la mancha de asfalto (Phyllachora maydis) en maíz con Sentinel-2 y PlanetScope", level=1)
for f, c in S:
    d.add_paragraph().add_run().add_picture(F + f, width=Cm(16)); p = d.add_paragraph(); a, b = c.split(". ", 1); r = p.add_run(a + ". "); r.bold = True; p.add_run(b)
d.save("manuscrito/Material_suplementario_TarSpot.docx"); print("ok")

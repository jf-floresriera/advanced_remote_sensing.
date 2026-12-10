# Guía 05: Modelado predictivo de severidad, incidencia y fenología

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Entrenar y validar modelos interpretables sin fuga de datos |
| Dificultad | Avanzado |
| Insumos | `tabla_maestra.parquet` (Guía 04) |
| Productos | Métricas, importancia de variables, modelo guardado |
| Librerías | `scikit-learn`, `xgboost`, `shap`, `pandas` |

## Contexto

Con pocas fechas por sitio, un modelo complejo memoriza el tiempo y no la enfermedad. El diseño correcto compara contra una línea base lineal, usa validación por bloques espaciales y por fechas, y trabaja con anomalías para quitar el efecto de la madurez. Aprendizaje profundo no se justifica con este tamaño de muestra.

## Requisitos
```bash
pip install scikit-learn xgboost shap pandas pyarrow
```

## Procedimiento

### 1. Preparación
```python
import pandas as pd, numpy as np
m = pd.read_parquet("tablas/tabla_maestra.parquet").dropna(subset=["sev_sup"])
X_cols = [c for c in m if c.endswith("_anom")] + ["dap"]
y = np.log1p(m["sev_sup"])                      # severidad es muy asimétrica
grupos_esp = m["bloque"]                         # bloques espaciales (p. ej. 3x3 celdas)
grupos_fecha = m["fecha"].dt.strftime("%Y%m%d")
```

### 2. Modelos y validación
```python
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBRegressor

modelos = {
 "Ridge (base)": make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13))),
 "RandomForest": RandomForestRegressor(500, min_samples_leaf=5, n_jobs=-1, random_state=0),
 "XGBoost": XGBRegressor(n_estimators=400, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=0)}
for nombre, g in [("bloque espacial", grupos_esp), ("fecha fuera", grupos_fecha)]:
    cv = GroupKFold(n_splits=5)
    for k, mod in modelos.items():
        p = cross_val_predict(mod, m[X_cols], y, cv=cv, groups=g)
        print(nombre, k, metricas(y, p))
```

### 3. Métricas
Regresión: $R^2 = 1 - \frac{\sum (y_i-\hat y_i)^2}{\sum (y_i-\bar y)^2}$, $RMSE = \sqrt{\frac{1}{n}\sum (y_i-\hat y_i)^2}$, $MAE = \frac{1}{n}\sum |y_i-\hat y_i|$.
Clasificación (por ejemplo presencia/ausencia o clases de severidad): F1, precisión, recall y kappa de Cohen.
```python
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
def metricas(y, p): return dict(R2=r2_score(y, p), RMSE=mean_squared_error(y, p) ** .5, MAE=mean_absolute_error(y, p))
```

### 4. Interpretación
```python
import shap
mod = modelos["XGBoost"].fit(m[X_cols], y)
sh = shap.TreeExplainer(mod).shap_values(m[X_cols])
shap.summary_plot(sh, m[X_cols])
```

## Validación y errores comunes
- **Fuga espacial:** validación aleatoria mezcla celdas vecinas y infla $R^2$; usar `GroupKFold` por bloque.
- **Fuga temporal:** dejar fechas completas fuera.
- **Madurez:** si el modelo solo mejora con `dap`, no hay señal de enfermedad. Comparar contra un modelo solo con `dap`.
- Reportar siempre la línea base y el intervalo (repeticiones con semillas distintas).

## Respaldo
Métricas y modelos en `resultados/` (privado). El código sí puede ir a GitHub.

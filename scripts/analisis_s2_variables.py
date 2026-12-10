"""Cruza la serie Sentinel-2 (12 indices, mediana y media) con TODAS las variables de campo a nivel de lote:
severidad (4 definiciones), incidencia, fenologia, otras enfermedades y senescencia. Genera figuras y tablas."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, rankdata
S2 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha", "siembra"])  # todas las fechas con >=70 % del LOTE claro (mascara SCL + 1 px); RICE sin zona de agua; SEPAC/SWPAC con poligono y borde -10 m
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["planting_date"] = pd.to_datetime(d.planting_date)
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
for v in ["tar", "gls", "src", "nclb", "sen", "disease", "stage_pos"]: d[v] = pd.to_numeric(d[v], errors="coerce")
IND = ["NDVI", "GNDVI", "NDRE", "NDRE2", "CIre", "MTCI", "EVI", "OSAVI", "NDMI", "NBR", "PSRI", "NDWI"]
def campo(anio, cod):
    s = d[(d.Year == anio) & (d.Location == cod)]
    t = s[s.tar_valid & s.tar.notna()]
    w = t.pivot_table(index=["Date", "grid"], columns="leaf", values="tar", aggfunc="mean")
    for c in ["E2+3", "E2", "L5"]:
        if c not in w: w[c] = np.nan
    w["max3"] = w[["E2+3", "E2", "L5"]].max(axis=1); w["suma3"] = w[["E2+3", "E2", "L5"]].sum(axis=1, min_count=1); w["prom3"] = w[["E2+3", "E2", "L5"]].mean(axis=1)
    f = w.groupby("Date")[["E2+3", "E2", "max3", "suma3", "prom3"]].mean().rename(columns={"E2+3": "sev_sup", "E2": "sev_mazorca", "max3": "sev_max3", "suma3": "sev_suma3", "prom3": "sev_prom3"})
    pl = t.assign(p=t.tar > 0).groupby(["Date", "plant_id"]).p.max().groupby("Date").mean() * 100; f["incid_planta_%"] = pl
    f["incid_sup_%"] = t[t.leaf == "E2+3"].assign(p=lambda x: x.tar > 0).groupby("Date").p.mean() * 100
    for v in ["gls", "src", "nclb", "sen", "disease"]:
        m = s.groupby("Date")[v].mean(); 
        if (m > 0).sum() >= 3: f[v] = m
    f["fenologia"] = s.groupby("Date").stage_pos.mean(); f["dap"] = (f.index - s.planting_date.min()).days
    return f
def unir(f, g):
    g = g.set_index("fecha"); filas = []
    for fe, r in f.iterrows():
        j = (abs(g.index - fe)).argmin()
        if abs((g.index[j] - fe).days) <= 3: filas.append({**r.to_dict(), "fecha": fe, **{c: g.iloc[j][c] for c in g.columns if c.split("_")[0] in IND}})
    return pd.DataFrame(filas)
def parcial(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz); ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return np.corrcoef(ex, ey)[0, 1]
FOCO = [(2021, "PPAC"), (2021, "RSP"), (2024, "PPAC")]
# ---------- Figura 1: avance del cultivo (todos los sitios-ano) ----------
sitios = sorted(S2.groupby(["anio", "sitio"]).groups.keys())
fig, axs = plt.subplots(5, 2, figsize=(15, 17), sharey=True); axs = axs.ravel()
for a, (anio, cod) in zip(axs, sitios):
    g = S2[(S2.anio == anio) & (S2.sitio == cod)].sort_values("fecha"); dap = (g.fecha - g.siembra).dt.days
    a.fill_between(dap, g.NDVI_q25, g.NDVI_q75, color="tab:green", alpha=.2); a.plot(dap, g.NDVI_med, "o-", color="tab:green", ms=3, label="NDVI (mediana)")
    a.fill_between(dap, g.NDRE_q25, g.NDRE_q75, color="tab:purple", alpha=.15); a.plot(dap, g.NDRE_med, "s-", color="tab:purple", ms=3, label="NDRE (mediana)")
    try:
        f = campo(anio, cod); b = a.twinx(); b.plot(f.dap, f.sev_max3.clip(lower=.01), "r^--", ms=4, label="severidad máx. 3 hojas (%)"); b.set_yscale("log"); b.set_ylim(.01, 100)
        for x, st in zip(f.dap, f.fenologia): a.annotate(f"{st:.1f}" if pd.notna(st) else "", (x, 1.0), xycoords=("data", "axes fraction"), ha="center", fontsize=6, color="gray")
    except Exception: pass
    a.set_title(f"{cod} {anio} · siembra {g.siembra.iloc[0]:%d-%b} · {g.nota.iloc[0][:30]}", fontsize=9); a.set_ylim(0, 1); a.set_xlabel("días después de siembra")
axs[0].legend(loc="lower center", fontsize=7)
fig.suptitle("Avance del cultivo con Sentinel-2 (mediana y rango intercuartil del lote) · números grises = fenología (V=<6, R1≈6…)\nrojo = severidad (escala log, eje derecho)", y=.995)
fig.tight_layout(); fig.savefig("resultados/S2_avance_cultivo_todos.png", dpi=110); plt.close(fig)
# ---------- Figuras 2-3: sitios con enfermedad ----------
tab = []
for anio, cod in FOCO:
    g = S2[(S2.anio == anio) & (S2.sitio == cod)].sort_values("fecha"); f = campo(anio, cod); m = unir(f, g)
    fig, ax = plt.subplots(4, 1, figsize=(10, 13), sharex=True)
    for c, e in [("sev_sup", "dosel superior"), ("sev_mazorca", "hoja mazorca"), ("sev_max3", "máximo de 3 hojas"), ("sev_suma3", "suma de 3 hojas"), ("sev_prom3", "promedio de 3 hojas")]: ax[0].plot(f.index, f[c].clip(lower=.001), "o-", label=e, ms=3)
    ax[0].set_yscale("log"); ax[0].set_ylabel("severidad % (log)"); ax[0].legend(fontsize=7); ax[0].set_title(f"{cod} {anio}: severidad con 5 definiciones")
    ax[1].plot(f.index, f["incid_planta_%"], "o-", label="incidencia (plantas con tar spot)"); ax[1].plot(f.index, f["incid_sup_%"], "s--", label="incidencia dosel superior"); ax[1].set_ylabel("incidencia %")
    b = ax[1].twinx(); b.plot(f.index, f.fenologia, "k.:", label="fenología (V<6, R1=6…)"); b.set_ylabel("estado fenológico"); ax[1].legend(loc="upper left", fontsize=7)
    for v in ["gls", "src", "nclb", "sen", "disease"]:
        if v in f: ax[2].plot(f.index, f[v], "o-", ms=3, label={"gls": "mancha gris", "src": "roya sureña", "nclb": "tizón norte", "sen": "senescencia", "disease": "otra enfermedad"}[v])
    ax[2].set_ylabel("% (otras variables)"); ax[2].legend(fontsize=7); ax[2].set_title("otras variables de campo")
    for c, col in [("NDRE_med", "tab:purple"), ("NDVI_med", "tab:green"), ("CIre_med", "tab:blue"), ("PSRI_med", "tab:red")]:
        z = (g[c] - g[c].min()) / (g[c].max() - g[c].min()); ax[3].plot(g.fecha, z, "o-", ms=3, color=col, label=c.replace("_med", " (mediana, escalado 0-1)"))
    ax[3].legend(fontsize=7, ncol=2); ax[3].set_title("Sentinel-2: índices del lote"); fig.tight_layout(); fig.savefig(f"resultados/S2_variables_{cod}_{anio}.png", dpi=110); plt.close(fig)
    # correlaciones (cruda y parcial controlando los dias despues de siembra), mediana y media
    vars_ = [c for c in m.columns if c.startswith("sev_") or c.startswith("incid") or c in ["fenologia", "gls", "src", "nclb", "sen", "disease"]]
    for v in vars_:
        for ind in IND:
            for est in ["med", "media"]:
                t = m[[v, f"{ind}_{est}", "dap"]].dropna()
                if len(t) >= 5 and t[v].nunique() > 2: tab.append(dict(anio=anio, sitio=cod, variable=v, indice=ind, estadistico=est, n=len(t), rho=spearmanr(t[v], t[f"{ind}_{est}"])[0], rho_parcial_dap=parcial(t[v], t[f"{ind}_{est}"], t.dap)))
T = pd.DataFrame(tab); T.to_csv("resultados/s2_correlaciones_variables.csv", index=False)
for tipo, col in [("cruda", "rho"), ("parcial", "rho_parcial_dap")]:
    fig, axs = plt.subplots(1, 3, figsize=(19, 6.5))
    for a, (anio, cod) in zip(axs, FOCO):
        p = T[(T.anio == anio) & (T.sitio == cod) & (T.estadistico == "med")].pivot(index="indice", columns="variable", values=col).reindex(IND)
        im = a.imshow(p.values.astype(float), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto"); a.set_xticks(range(p.shape[1])); a.set_xticklabels(p.columns, rotation=60, ha="right", fontsize=8); a.set_yticks(range(len(IND))); a.set_yticklabels(IND, fontsize=8)
        for i in range(p.shape[0]):
            for j in range(p.shape[1]):
                if pd.notna(p.values[i, j]): a.text(j, i, f"{p.values[i, j]:.1f}", ha="center", va="center", fontsize=6)
        a.set_title(f"{cod} {anio} · n={int(T[(T.anio == anio) & (T.sitio == cod)].n.median())} fechas")
    fig.colorbar(im, ax=axs, shrink=.7, label="Spearman"); fig.suptitle(f"Correlación {tipo} (mediana de píxeles del lote) entre índices Sentinel-2 y variables de campo" + (" · controlando días después de siembra" if tipo == "parcial" else ""))
    fig.savefig(f"resultados/S2_heatmap_correlaciones_{tipo}.png", dpi=110, bbox_inches="tight"); plt.close(fig)
# mediana vs media
w = T.pivot_table(index=["anio", "sitio", "variable", "indice"], columns="estadistico", values="rho_parcial_dap").dropna()
fig, a = plt.subplots(figsize=(5.5, 5.5)); a.scatter(w.media, w["med"], s=8); a.plot([-1, 1], [-1, 1], "k:"); a.set_xlabel("correlación parcial con la MEDIA"); a.set_ylabel("correlación parcial con la MEDIANA"); a.set_title("Mediana vs media de píxeles")
fig.savefig("resultados/S2_mediana_vs_media.png", dpi=110, bbox_inches="tight")
mejor = T[(T.estadistico == "med") & T.variable.str.startswith("sev_max3")].sort_values("rho_parcial_dap")
print("Mejores indices (parcial, DAP) vs severidad max3, mediana:"); print(mejor.groupby("indice").rho_parcial_dap.mean().sort_values().round(2).to_dict())
print("mediana vs media, diferencia absoluta media de rho parcial:", round((w["med"] - w.media).abs().mean(), 3))

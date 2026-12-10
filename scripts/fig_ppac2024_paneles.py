"""PPAC 2024: figuras multipanel (a, b, c...) de distribucion espacial, serie temporal (Hovmoller) y Sentinel-2."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, string
import sys; sys.path.insert(0, 'scripts'); from estilo_mdpi import ANCHO
from matplotlib.colors import LogNorm
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date)
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
d = d[(d.Year == 2024) & (d.Location == "PPAC") & d.tar_valid].copy(); d["tar"] = pd.to_numeric(d.tar, errors="coerce"); d["stage_pos"] = pd.to_numeric(d.stage_pos, errors="coerce")
h = d[(d.leaf == "E2+3") & d.tar.notna()]
cel = h.groupby(["Date", "grid"]).tar.mean().reset_index(); cel["f"] = cel.grid.str[0].map(ord) - 65; cel["c"] = cel.grid.str[1:].astype(int) - 1
fechas = sorted(cel.Date.unique()); siembra = pd.to_datetime(d.planting_date.iloc[0])
def mat(f):
    m = np.full((9, 15), np.nan); s = cel[cel.Date == f]; m[s.f, s.c] = s.tar.values; return m
M = {f: mat(f) for f in fechas}; vmax = max(np.nanmax(m) for m in M.values())
letras = string.ascii_lowercase; AS = 11.8 / 9.1
# ---------- Figura A: mapas por fecha ----------
sel = fechas[-8:]; fig, axs = plt.subplots(2, 4, figsize=(ANCHO, ANCHO*.46), constrained_layout=True); axs = axs.ravel()
for i, (a, f) in enumerate(zip(axs, sel)):
    m = M[f]; im = a.imshow(np.where(m > 0, m, np.nan), cmap="YlOrRd", norm=LogNorm(0.01, vmax), aspect=AS)
    a.imshow(np.where(m == 0, 1, np.nan), cmap="Greys", vmin=0, vmax=3, aspect=AS)
    a.set_title(f"{pd.Timestamp(f):%d-%b} · {(pd.Timestamp(f) - siembra).days} DAP · {np.nanmean(m):.2f} %", fontsize=7)
    a.text(.03, .95, f"({letras[i]})", transform=a.transAxes, fontweight="bold", fontsize=10, va="top", bbox=dict(fc="w", ec="none", pad=1.2, alpha=.9))
    a.set_xticks([0, 7, 14]); a.set_xticklabels(["1 (O)", "8", "15 (E)"], fontsize=7); a.set_yticks([0, 8]); a.set_yticklabels(["A (N)", "I (S)"], fontsize=7)
cb = fig.colorbar(im, ax=axs.tolist(), location="right", shrink=.85, pad=.01, aspect=30); cb.set_label("severidad % dosel superior (log; gris = 0 %)", fontsize=7)
fig.suptitle("PPAC 2024 · distribución espacial de la severidad de tar spot por celda (135 celdas)"); fig.savefig("resultados/FigA_ppac2024_mapas.png", dpi=300); plt.close(fig)
# ---------- Figura B: serie temporal (Hovmoller), incidencia, fenologia y Sentinel-2 ----------
S2 = pd.read_csv("resultados/s2_serie_ppac_rsp_viejo.csv", parse_dates=["fecha"]); S2 = S2[(S2.anio == 2024) & (S2.sitio == "PPAC")].sort_values("fecha")
fig, ax = plt.subplots(3, 2, figsize=(ANCHO, ANCHO*.85), constrained_layout=True); ax = ax.ravel(); X = [pd.Timestamp(f) for f in fechas]
for k, (eje, nombre, lab) in enumerate([(0, "columna (O→E)", "col"), (1, "fila (N→S)", "fila")]):
    H = np.array([np.nanmean(M[f], axis=eje) for f in fechas]).T
    im = ax[k].imshow(np.where(H > 0, H, np.nan), aspect="auto", cmap="YlOrRd", norm=LogNorm(0.01, vmax), extent=[0, len(X), H.shape[0], 0])
    ax[k].set_xticks(np.arange(len(X)) + .5); ax[k].set_xticklabels([f"{x:%d-%b}" for x in X], rotation=60, fontsize=7); ax[k].set_ylabel(nombre); ax[k].set_title(f"severidad por {nombre}", fontsize=7); n_ = H.shape[0]; ax[k].set_yticks(np.arange(n_) + .5); ax[k].set_yticklabels([str(i+1) if eje == 0 else chr(65+i) for i in range(n_)], fontsize=5.5)
fig.colorbar(im, ax=ax[:2], shrink=.7, label="severidad % (log)")
dist = [cel[cel.Date == f].tar.clip(lower=.01).values for f in fechas]
ax[2].boxplot(dist, positions=range(len(X)), widths=.6, showfliers=True, flierprops=dict(ms=2)); ax[2].set_yscale("log"); ax[2].set_xticks(range(len(X))); ax[2].set_xticklabels([f"{x:%d-%b}" for x in X], rotation=60, fontsize=7); ax[2].set_ylabel("severidad % entre celdas (log)"); ax[2].set_title("distribución entre celdas por fecha", fontsize=7)
inc = h.assign(p=h.tar > 0).groupby("Date").p.mean() * 100; fen = d.groupby("Date").stage_pos.mean()
ax[3].bar(inc.index, inc.values, width=3, color="tab:blue", label="incidencia (% plantas, dosel sup.)"); ax[3].set_ylabel("incidencia %"); b = ax[3].twinx(); b.plot(fen.index, fen.values, "k.-", label="fenología"); b.set_ylabel("estado fenológico (V<6, R1=6…)"); ax[3].set_title("incidencia y fenología", fontsize=7); h1, l1 = ax[3].get_legend_handles_labels(); h2, l2 = b.get_legend_handles_labels(); ax[3].legend(h1 + h2, ["incidencia (%)", "fenología"], loc="upper left", fontsize=6)
for c, col in [("NDVI_med", "tab:green"), ("NDRE_med", "tab:purple"), ("PSRI_med", "tab:red")]:
    ax[4].plot(S2.fecha, (S2[c] - S2[c].min()) / (S2[c].max() - S2[c].min()), "o-", ms=3, color=col, label=c.replace("_med", ""))
ax[4].legend(loc="upper center", bbox_to_anchor=(.5, -.13), ncol=3, fontsize=6, frameon=False); ax[4].set_ylabel("índice escalado 0–1"); ax[4].set_title("Sentinel-2, mediana del lote", fontsize=7)
sv = cel.groupby("Date").tar.mean(); ax[5].plot(sv.index, sv.values.clip(min=.01), "r^-", label="severidad media %"); ax[5].set_yscale("log")
ax[5].plot(inc.index, inc.values.clip(min=.01), "bs--", ms=3, label="incidencia %"); ax[5].legend(loc="upper center", bbox_to_anchor=(.5, -.13), ncol=2, fontsize=6, frameon=False); ax[5].set_title("severidad e incidencia", fontsize=7)
import matplotlib.dates as mdates
for a in (ax[3], ax[4], ax[5]):
    a.xaxis.set_major_locator(mdates.MonthLocator()); a.xaxis.set_minor_locator(mdates.WeekdayLocator(byweekday=0)); a.xaxis.set_major_formatter(mdates.DateFormatter("%d-%b"))
ax[2].set_ylabel("severidad % (log)")
for i, a in enumerate(ax): t = a.get_title(); a.set_title(""); a.set_title(f"$\\bf{{({letras[i]})}}$  {t}", loc="left", fontsize=8)
fig.suptitle("PPAC 2024 · serie temporal de la epidemia y señal de Sentinel-2"); fig.savefig("resultados/FigB_ppac2024_serie_temporal.png", dpi=300); plt.close(fig)
print("ok", len(fechas), "fechas")

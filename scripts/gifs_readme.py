"""Genera las animaciones del README (docs/img/*.gif): (1) evolución de la severidad por celda en PPAC 2024; (2) avance del cultivo (NDVI Sentinel-2) y de la epidemia en las 4 localidades."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.animation import FuncAnimation, PillowWriter
# --- 1. severidad por celda PPAC 2024 (requiere la base de campo) ---
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
s = d[(d.Year == 2024) & (d.Location == "PPAC") & d.tar_valid & d.tar.notna() & (d.leaf == "E2+3")]
cel = s.groupby(["Date", "grid"]).tar.mean().reset_index(); cel["f"] = cel.grid.str[0].map(ord) - 65; cel["c"] = cel.grid.str[1:].astype(int) - 1
F = sorted(cel.Date.unique()); vmax = cel.tar.max()
fig, ax = plt.subplots(figsize=(5.2, 3.6)); im = ax.imshow(np.full((9, 15), np.nan), cmap="YlOrRd", norm=LogNorm(.01, vmax), aspect=11.8/9.1)
fig.colorbar(im, ax=ax, label="severidad % (log)"); ax.set_xticks([0, 14]); ax.set_xticklabels(["1 (O)", "15 (E)"]); ax.set_yticks([0, 8]); ax.set_yticklabels(["A (N)", "I (S)"]); t = ax.set_title("")
def paso(i):
    q = cel[cel.Date == F[i]]; M = np.full((9, 15), np.nan); M[q.f, q.c] = q.tar.clip(lower=.01).values; im.set_data(M)
    t.set_text(f"PPAC 2024 · tar spot por celda · {pd.Timestamp(F[i]):%d-%b} · media {q.tar.mean():.2f} %"); return im, t
FuncAnimation(fig, paso, frames=len(F), interval=900).save("docs/img/severidad_ppac2024.gif", writer=PillowWriter(fps=1.2), dpi=110); plt.close(fig)
# --- 2. NDVI Sentinel-2 y severidad de las 4 localidades (curvas que se dibujan en el tiempo) ---
v = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha", "siembra"]); v["dap"] = (v.fecha - v.siembra).dt.days
SEL = [("PPAC", 2021, "#2a78d6"), ("PPAC", 2024, "#7fb3ea"), ("RSP", 2021, "#eb6834"), ("SWPAC", 2021, "#eda100"), ("SEPAC", 2022, "#1baf7a")]
fig, ax = plt.subplots(figsize=(6, 3.6)); lines = {}
for c, a, col in SEL:
    lines[(c, a)], = ax.plot([], [], "-", color=col, lw=2, label=f"{'RICE' if c == 'RSP' else c} {a}")
ax.set_xlim(0, 150); ax.set_ylim(0, 1); ax.set_xlabel("días después de siembra"); ax.set_ylabel("NDVI Sentinel-2 (mediana del lote)"); ax.legend(fontsize=7, loc="lower center", ncol=3); ax.grid(alpha=.3)
t2 = ax.set_title("")
def paso2(dia):
    for (c, a), ln in lines.items():
        q = v[(v.sitio == c) & (v.anio == a) & (v.dap <= dia)].sort_values("dap"); ln.set_data(q.dap, q.NDVI_med)
    t2.set_text(f"Avance del cultivo · día {dia} después de siembra"); return list(lines.values()) + [t2]
FuncAnimation(fig, paso2, frames=list(range(0, 151, 4)), interval=120).save("docs/img/ndvi_localidades.gif", writer=PillowWriter(fps=10), dpi=100); plt.close(fig)
print("ok")

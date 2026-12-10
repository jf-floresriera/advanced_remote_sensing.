"""Estilo de figuras para Remote Sensing (MDPI): ancho de pagina completa ~17.5 cm, texto >= 7-8 pt, 300 dpi, paneles (a), (b)..."""
import matplotlib as mpl
ANCHO = 17.5 / 2.54   # pulgadas (pagina completa)
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "figure.dpi": 100, "savefig.dpi": 300, "axes.linewidth": .6, "lines.linewidth": 1.1})

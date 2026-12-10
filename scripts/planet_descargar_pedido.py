"""Descarga (o reanuda) los archivos de un pedido Planet YA HECHO, sin crear pedidos nuevos (no gasta cuota). Uso: python planet_descargar_pedido.py ORDER_ID CARPETA LOG"""
import os, sys, time, requests
oid, out, logf = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(out, exist_ok=True)
s = requests.Session(); s.auth = (os.environ["PL_API_KEY"], "")
def log(m): l = f"{time.strftime('%H:%M:%S')}  {m}"; print(l, flush=True); open(logf, "a").write(l + "\n")
o = s.get(f"https://api.planet.com/compute/ops/orders/v2/{oid}", timeout=60).json(); log(f"pedido {oid}: estado {o['state']}, {len(o['_links']['results'])} archivos")
for res in o["_links"]["results"]:
    nombre = os.path.join(out, res["name"].replace("/", "_"))
    for intento in range(6):
        try:
            with s.get(res["location"], stream=True, timeout=300) as d:
                d.raise_for_status(); tmp = nombre + ".part"
                with open(tmp, "wb") as fh:
                    for b in d.iter_content(1 << 20): fh.write(b)
            os.replace(tmp, nombre); log(f"descargado {nombre}"); break
        except Exception as e:
            log(f"reintento {intento+1} {os.path.basename(nombre)}: {type(e).__name__}"); time.sleep(10)
log("Listo. Revise el panel de Planet y anote cuánto descontó realmente.")

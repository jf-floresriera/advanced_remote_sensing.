"""Lista escenas Sentinel-2 L2A (gratis, Microsoft Planetary Computer) sobre un lote."""
import sys, warnings; warnings.filterwarnings("ignore")
from pystac_client import Client
import planetary_computer as pc
sitios = {"PPAC": (41.4536, -86.9412), "RICE": (41.3192, -86.8011)}
sitio, ini, fin = sys.argv[1], sys.argv[2], sys.argv[3]
lat, lon = sitios[sitio]; b = 0.003
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
r = cat.search(collections=["sentinel-2-l2a"], bbox=[lon-b, lat-b, lon+b, lat+b],
               datetime=f"{ini}/{fin}", query={"eo:cloud_cover": {"lt": 30}})
for i in sorted(r.items(), key=lambda x: x.datetime):
    print(i.datetime.date(), f"nube {i.properties['eo:cloud_cover']:.0f}%", i.id)

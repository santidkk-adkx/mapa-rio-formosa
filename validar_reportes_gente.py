"""Revisa el reportes_gente.json del mapa antes de publicarlo: python validar_reportes_gente.py RUTA/reportes_gente.json

Son los reportes que mandan los vecinos por el formulario. Esto controla lo que se puede controlar con reglas fijas
(lugar, fecha, enlace de una red conocida, sin teléfonos ni correos, sin repetidos). Si el texto es adecuado lo decide
quien revisa. Si algo falla, sale con error y no hay que publicar.
"""
import json
import re
import sys
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlparse

from validar_reportes import CIUDAD, DIAS_VIGENCIA

MAXIMO = 40  # más que esto tapa el mapa
LARGO = 200
PASA = {  # igual que en la página y en el formulario
    "Hay agua en la calle", "Hay agua en casas", "El agua está cerca, todavía no entró",
    "Se rompió o filtra una defensa", "No anda una bomba o un desagüe", "El agua ya bajó",
}
SIN_AGUA = "Dicen que acá no hay agua"  # no está en el formulario: se carga a mano
REDES = ("instagram.com", "facebook.com", "fb.watch", "tiktok.com", "youtube.com", "youtu.be", "x.com", "twitter.com", "threads.net", "threads.com")
CAMPOS = {"lat", "lon", "pasa", "fecha", "comentario", "enlace", "confirmado"}  # "confirmado": true va solo a mano, con el sí de Santiago
NO_VA = re.compile(r"https?:|www\.|@|\.com\b|(?:\d[\s().-]*){7,}", re.I)  # enlaces, correos, cuentas y teléfonos


def errores(datos, hoy):
    sal, vistos, enlaces = [], set(), set()
    if len(datos["reportes"]) > MAXIMO:
        sal.append(f"hay más de {MAXIMO} reportes: dejar los más nuevos")
    sur, oeste, norte, este = CIUDAD
    for i, r in enumerate(datos["reportes"]):
        donde = f"reporte {i} ({r.get('fecha')})"
        if set(r) - CAMPOS:
            sal.append(f"{donde}: campos de más: {', '.join(sorted(set(r) - CAMPOS))}")
        lat, lon = r.get("lat"), r.get("lon")
        if not all(isinstance(v, (int, float)) for v in (lat, lon)) or not (sur < lat < norte and oeste < lon < este):
            sal.append(f"{donde}: el punto no está en el mapa")
            continue
        if r.get("pasa") not in PASA | {SIN_AGUA}:
            sal.append(f"{donde}: 'pasa' no es una de las opciones")
        try:
            dias = (hoy - date.fromisoformat(r.get("fecha", ""))).days
        except (TypeError, ValueError):
            sal.append(f"{donde}: fecha inválida")
        else:
            if dias < 0:
                sal.append(f"{donde}: fecha futura")
            if dias > DIAS_VIGENCIA:
                sal.append(f"{donde}: tiene más de {DIAS_VIGENCIA} días, hay que sacarlo")
        if "confirmado" in r and (r["confirmado"] is not True or r.get("pasa") not in {"Hay agua en la calle", "Hay agua en casas"} or not r.get("comentario")):
            sal.append(f"{donde}: \"confirmado\" vale true, solo con agua en la calle o en casas y con comentario")
        texto = r.get("comentario", "")
        if not isinstance(texto, str) or len(texto) > LARGO or NO_VA.search(texto):
            sal.append(f"{donde}: el comentario es largo o tiene un enlace, correo, cuenta o teléfono")
        if "enlace" in r:
            url = urlparse(str(r["enlace"]))
            host = url.hostname or ""
            if url.scheme != "https" or not any(host == d or host.endswith("." + d) for d in REDES):
                sal.append(f"{donde}: el enlace no es de una red aceptada ({host})")
            clave = (host.removeprefix("www."), url.path.rstrip("/"), url.query if "youtube" in host or "facebook" in host else "")
            if clave in enlaces:
                sal.append(f"{donde}: enlace repetido")
            enlaces.add(clave)
        clave = (round(lat, 3), round(lon, 3), r.get("pasa"))  # unos 100 m
        if clave in vistos:
            sal.append(f"{donde}: repite otro del mismo lugar")
        vistos.add(clave)
    return sal


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Uso: python validar_reportes_gente.py RUTA/reportes_gente.json")
    hoy = (datetime.now(timezone.utc) - timedelta(hours=3)).date()
    problemas = errores(json.loads(Path(sys.argv[1]).read_text("utf-8")), hoy)
    print("\n".join(problemas) or "reportes_gente.json cumple las reglas")
    sys.exit(bool(problemas))

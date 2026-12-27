"""Revisa el reportes.json del mapa antes de publicarlo: python validar_reportes.py RUTA/reportes.json

Si algo no cumple las reglas, sale con error y no hay que publicar.

Reglas: cada reporte necesita dos medios distintos de la lista, o una fuente oficial; el enlace tiene que ser
del medio que dice; el barrio o la estación de bombeo tiene que existir en el mapa; y la noticia más nueva no
puede tener más de DIAS_VIGENCIA días. Un video de redes (tipo "video") se carga solo a mano, con un lugar dentro de
la ciudad, y el mapa lo muestra aparte, como sin confirmar: no necesita un segundo medio.
Un punto que no es un barrio, como una avenida (tipo "lugar"), también se carga solo a mano: le alcanza un medio de la
lista, si Santiago lo dio por confirmado, y puede sumar enlaces a redes. Con "corte": true es una calle cortada, y el mapa no
dice que tenga agua.
"""
import json
import sys
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlparse

RAIZ = Path(__file__).parent
DIAS_VIGENCIA = 4  # igual que en la página
MEDIOS = {
    "El Comercial": "elcomercial.com.ar",
    "Diario Opinión": "diariopinion.com.ar",
    "El Monterizo": "elmonterizo.com",
    "Prensa Libre": "prensalibreformosa.com",
    "La Mañana": ("xn--lamaanaonline-lkb.com.ar", "instagram.com"),  # en Instagram: comprobar a mano que la cuenta sea @diariolamanana
    "NEA Hoy": "neahoy.com",
    "Diario Ahora Litoral": "instagram.com",  # publica en Instagram: comprobar a mano que la cuenta sea @diarioahoralitoral
    "Radio Uno Formosa": "instagram.com",  # publica en Instagram: comprobar a mano que la cuenta sea @radiounofsa
}
OFICIALES = {
    "Gobierno de Formosa": "formosa.gob.ar",
    "Agenfor": "agenfor.com.ar",
    "Prefectura Naval": "argentina.gob.ar",
}
REDES = {"Instagram": "instagram.com"}
ACEPTADOS = {"video": REDES, "lugar": {**MEDIOS, **OFICIALES, **REDES}}  # los demás: medios y oficiales
CIUDAD = (-26.292, -58.308, -26.086, -58.122)  # sur, oeste, norte, este: lo que cubre el mapa


def errores(datos, hoy):
    barrios = {f["properties"]["nombre"] for f in json.loads((RAIZ / "datos/barrios_formosa_capital.geojson").read_text("utf-8"))["features"]}
    defensas = json.loads((RAIZ / "datos/defensas_ciudad_wgs84.geojson").read_text("utf-8"))["features"]
    bombas = {f["properties"].get("codigo") for f in defensas if f["properties"].get("tipo") == "estacion_bombeo"}
    sal = []
    for i, r in enumerate(datos["reportes"]):
        donde = r.get("barrio") or r.get("nombre") or f"reporte {i}"
        if r.get("tipo") == "inundado":
            if r.get("barrio") not in barrios:
                sal.append(f"{donde}: el barrio no está en el mapa")
        elif r.get("tipo") == "critico":
            if r.get("punto") not in bombas or not r.get("nombre"):
                sal.append(f"{donde}: falta el nombre o la estación no está en el mapa")
        elif r.get("tipo") in ("video", "lugar"):
            sur, oeste, norte, este = CIUDAD
            if not r.get("nombre") or not (sur < r.get("lat", 0) < norte and oeste < r.get("lon", 0) < este):
                sal.append(f"{donde}: falta el nombre o el lugar no está en el mapa")
        else:
            sal.append(f"{donde}: tipo desconocido")
        if "corte" in r and (r["corte"] is not True or r.get("tipo") != "lugar"):
            sal.append(f"{donde}: \"corte\" solo va en un lugar y vale true")
        if not r.get("que"):
            sal.append(f"{donde}: falta qué pasa")
        medios, oficial, fechas = set(), False, []
        for f in r.get("fuentes", []):
            url, dominios = urlparse(f["url"]), ACEPTADOS.get(r.get("tipo"), {**MEDIOS, **OFICIALES}).get(f["medio"])
            dominios = (dominios,) if isinstance(dominios, str) else dominios or ()
            host = url.hostname or ""
            if url.scheme != "https" or not any(host == d or host.endswith("." + d) for d in dominios):
                sal.append(f"{donde}: fuente no aceptada ({f['medio']}, {host})")
                continue
            fecha = date.fromisoformat(f["fecha"])
            if fecha > hoy:
                sal.append(f"{donde}: fecha futura en {f['medio']}")
            medios.add(f["medio"])
            oficial |= f["medio"] in OFICIALES
            fechas.append(fecha)
        if r.get("tipo") == "video":
            if not medios:
                sal.append(f"{donde}: falta el enlace al video")
        elif r.get("tipo") == "lugar":
            if not medios - set(REDES):
                sal.append(f"{donde}: hace falta un medio de la lista")
        elif len(medios) < 2 and not oficial:
            sal.append(f"{donde}: hacen falta dos medios distintos o una fuente oficial")
        if fechas and (hoy - max(fechas)).days > DIAS_VIGENCIA:
            sal.append(f"{donde}: sin noticias hace más de {DIAS_VIGENCIA} días, hay que sacarlo")
    return sal


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Uso: python validar_reportes.py RUTA/reportes.json")
    hoy = (datetime.now(timezone.utc) - timedelta(hours=3)).date()
    problemas = errores(json.loads(Path(sys.argv[1]).read_text("utf-8")), hoy)
    print("\n".join(problemas) or "reportes.json cumple las reglas")
    sys.exit(bool(problemas))

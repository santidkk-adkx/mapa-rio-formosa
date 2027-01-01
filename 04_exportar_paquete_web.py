"""Fase 4A: Exportador de paquete web Mobile-First de ultra-bajo peso y precisión de 2 cm.

Convierte las grillas hidráulicas UTM 21S (utm_z_rel_terreno.tif y utm_hcrit_E*.tif) a
Web Mercator (EPSG:3857) para superposición píxel-exacta sobre Mapas Web (Leaflet / Esri / OSM),
codifica cada matriz como imagen WebP sin pérdida de 16 bits en centímetros (R = byte alto,
G = byte bajo, B = máscara válida) y empaqueta todos los datos vectoriales y métricas en
web/datos_mapa_ciudad.js, con el terreno y el escenario inicial (E2). Los demás escenarios van en
web/datos_escenario_*.js, que la página baja solo si alguien los elige. Son .js y no imágenes sueltas
para que el mapa también funcione abierto desde el disco (file://).
"""
from __future__ import annotations

import base64
import io
import json
import re
from pathlib import Path

import numpy as np
from PIL import Image
from pyproj import Transformer
import rasterio
from rasterio.transform import from_bounds as transform_from_bounds
from rasterio.warp import reproject, Resampling
import shapely.geometry as sgeom
from shapely.ops import linemerge, transform as shapely_transform

RAIZ = Path(__file__).resolve().parent
DATOS = RAIZ / "datos"
WEB = RAIZ / "web"

# BBOX Web/Móvil que cubre los barrios del ejido ampliado (Nueva Pompeya a Namqom)
LON_MIN, LAT_MIN, LON_MAX, LAT_MAX = -58.308, -26.292, -58.122, -26.086
ESCENARIO_INICIAL = "E2"  # el único que se baja al abrir el mapa
# Las grillas se guardan en pasos de 2 cm: pesan un 20 % menos y no se nota. El control de la página llega a 13 m; para lo que se
# inunda más arriba alcanza con el decimal que muestra la ficha de un punto.
PASO_M, PASO_ALTO_M, ALTURA_MAX_CONTROL_M = 0.02, 0.1, 13.0

PUERTO_LAT = -26.1831944444444
PUERTO_LON = -58.1620277777778
CERO_PUERTO_IGN = 47.30
PENDIENTE_RIO_M_POR_KM = 0.0311

to_3857 = Transformer.from_crs("EPSG:4326", "EPSG:3857", always_xy=True)
to_wgs_from_3857 = Transformer.from_crs("EPSG:3857", "EPSG:4326", always_xy=True)
to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32721", always_xy=True)


def reproyectar_a_3857(tif_path: Path, dst_transform, width: int, height: int, resampling=Resampling.nearest) -> np.ndarray:
    with rasterio.open(tif_path) as src:
        out = np.full((height, width), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(src, 1),
            destination=out,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=dst_transform,
            dst_crs="EPSG:3857",
            src_nodata=None,
            dst_nodata=np.nan,
            resampling=resampling,
        )
    return out


def redondear(arr_m: np.ndarray, paso_alto_m: float = PASO_M) -> np.ndarray:
    paso = np.where(arr_m > ALTURA_MAX_CONTROL_M, paso_alto_m, PASO_M)
    return np.rint(arr_m / paso) * paso


def codificar_webp16_base64(arr_m: np.ndarray, offset_m: float = 10.0) -> tuple[str, float, int]:
    """Codifica matriz float32 (en metros) a uint16 en centímetros:
      u16 = round((val + offset_m) * 100), rango [-10.00 m, +645.34 m], resolución exacta = 0,01 m.
    R = u16 >> 8, G = u16 & 255, B = 255 si válido (0 si fuera de dominio).
    Devuelve (base64_str, max_abs_err_m, byte_len).
    """
    valid = np.isfinite(arr_m)
    clipped = np.where(valid, np.clip(arr_m, -offset_m, 540.0), 0.0)
    u16 = np.rint((clipped + offset_m) * 100.0).astype(np.uint16)

    # Verificar error máximo numérico dentro del rango operativo [4.0 m, 18.0 m]
    en_rango = valid & (arr_m >= -5.0) & (arr_m <= 25.0)
    rec = (u16.astype(np.float32) / 100.0) - offset_m
    max_err = float(np.max(np.abs(rec[en_rango] - arr_m[en_rango]))) if np.any(en_rango) else 0.0

    rgb = np.zeros((arr_m.shape[0], arr_m.shape[1], 3), dtype=np.uint8)
    rgb[..., 0] = (u16 >> 8).astype(np.uint8)
    rgb[..., 1] = (u16 & 0xFF).astype(np.uint8)
    rgb[..., 2] = np.where(valid, 255, 0).astype(np.uint8)

    buf = io.BytesIO()
    Image.fromarray(rgb, mode="RGB").save(buf, format="WEBP", lossless=True, quality=100, method=6)
    raw_bytes = buf.getvalue()
    b64 = base64.b64encode(raw_bytes).decode("ascii")
    return b64, max_err, len(raw_bytes)


ARCHIVOS_OSM = ("osm_formosa_ciudad_completa.json", "osm_calles_amanzanadas.json")
# Tramos que en OpenStreetMap figuran con otro nombre que el que usa la Municipalidad ("Carlos Pasarelli y Sandoval Eriberic", nota
# higiene-urbana/6207): en OSM es "Tte. Cnel. H. Sandoval", como la calle que sigue más al sur.
NOMBRES_DE_TRAMO = {1372114262: "Sandoval Eriberic"}


def leer_paquete_anterior() -> dict:
    texto = (WEB / "datos_mapa_ciudad.js").read_text(encoding="utf-8")
    return json.loads(texto[texto.index("{"):texto.rindex("}") + 1])


def guardar_paquete(paquete: dict) -> None:
    """Escribe el paquete inicial y, aparte, un archivo por cada escenario que no se ve al abrir."""
    rasters = paquete["rasters"]
    aparte = {k: v for k, v in rasters.items() if k not in ("z_rel", ESCENARIO_INICIAL)}
    inicial = {**paquete, "rasters": {k: v for k, v in rasters.items() if k not in aparte}}
    archivos = {"datos_mapa_ciudad.js": "window.FORMOSA_FLOOD_DATA = " + json.dumps(inicial, ensure_ascii=False, separators=(",", ":")) + ";\n"}
    for esc, b64 in aparte.items():
        archivos[f"datos_escenario_{esc}.js"] = f'window.FORMOSA_FLOOD_DATA.rasters.{esc} = "{b64}";\n'
    for nombre, contenido in archivos.items():
        (WEB / nombre).write_text(contenido, encoding="utf-8")
        print(f"[4B] web/{nombre}: {len(contenido.encode()) / 1e6:.2f} MB", flush=True)


def exportar_calles() -> list:
    """Calles de OpenStreetMap unidas por nombre, para dibujarlas sin depender de internet.

    Cada calle es [nombre, principal (1/0), [línea, ...]]; cada línea es [lon, lat, dlon, dlat, ...]
    en cienmilésimas de grado (~1 m), con diferencias respecto del punto anterior.
    """
    if not all((DATOS / a).exists() for a in ARCHIVOS_OSM):
        print("  Sin los archivos de OpenStreetMap en datos/: se dejan las calles del paquete anterior.", flush=True)
        return leer_paquete_anterior()["calles"]
    principales = {"trunk", "primary", "secondary", "tertiary"}
    locales = {"residential", "unclassified", "living_street"}
    zona = sgeom.box(LON_MIN, LAT_MIN, LON_MAX, LAT_MAX)
    grupos, vistos = {}, set()
    for archivo in ARCHIVOS_OSM:
        for el in json.loads((DATOS / archivo).read_text(encoding="utf-8"))["elements"]:
            tags = el.get("tags", {})
            tipo = tags.get("highway")
            if el["type"] != "way" or el["id"] in vistos or tipo not in principales | locales or len(el.get("geometry", [])) < 2:
                continue
            vistos.add(el["id"])
            linea = sgeom.LineString([(p["lon"], p["lat"]) for p in el["geometry"]]).simplify(0.00002)
            if linea.intersects(zona):
                nombre = NOMBRES_DE_TRAMO.get(el["id"], tags.get("name", "").strip())
                grupos.setdefault((nombre, int(tipo in principales)), []).append(linea)

    calles = []
    for (nombre, principal), lineas in sorted(grupos.items()):
        unidas = linemerge(lineas) if len(lineas) > 1 else lineas[0]
        partes = []
        for ln in getattr(unidas, "geoms", [unidas]):
            pts = np.rint(np.array(ln.coords) * 1e5).astype(int)
            partes.append(np.vstack([pts[:1], np.diff(pts, axis=0)]).ravel().tolist())
        calles.append([nombre, principal, partes])
    return calles


def altura_en_puerto(z_ign, lon, lat) -> np.ndarray:
    """Altura del hidrómetro con la que el río, con su pendiente, llega a esas cotas."""
    _, y = to_utm.transform(lon, lat)
    _, y_puerto = to_utm.transform(PUERTO_LON, PUERTO_LAT)
    return np.array(z_ign) - CERO_PUERTO_IGN - (np.array(y) - y_puerto) / 1000.0 * PENDIENTE_RIO_M_POR_KM


def exportar_avenidas() -> list[dict]:
    """Avenidas elevadas: trazado simplificado y altura de la calzada referida al puerto."""
    salida = []
    for a in json.loads((DATOS / "avenidas_elevadas.json").read_text(encoding="utf-8"))["avenidas"]:
        z = np.concatenate([altura_en_puerto(t["z"], t["lon"], t["lat"]) for t in a["tramos"]])
        lineas = []
        for t in a["tramos"]:
            ln = sgeom.LineString(list(zip(t["lon"], t["lat"]))).simplify(0.00003)
            lineas.append([[round(y, 5), round(x, 5)] for x, y in ln.coords])
        salida.append({"nombre": a["nombre"], "borde": a["borde"], "lineas": lineas,
                       "h_baja": round(float(np.percentile(z, 10)), 1), "h_alta": round(float(np.percentile(z, 90)), 1)})
    return salida


# Los cortes de la defensa se calculan de punta a punta, pero el mapa pone el signo en su lugar más bajo: el nombre dice dónde está el signo.
# Si se cambia uno, actualizar EN_FORMULARIO en la página: el formulario de avisos conserva los nombres viejos.
NOMBRE_CORTE = {
    "Lado oeste, entre Liborsi y San Antonio": "Lado oeste sin defensa, junto a Divino Niño Jesús",
    "San Agustín – La Floresta": "Corte de la defensa, junto a La Floresta",
    "San Juan Bautista – Parque Industrial": "Av. Avellaneda, junto al Parque Industrial",
}
# Calles con el nombre incompleto o sin tilde en OpenStreetMap
NOMBRE_CALLE = {
    "Ruta Nacional 11 Juan de Garay": "Ruta 11", "Av. Los Paraisos": "Av. Los Paraísos", "Av. Juan Martin de Pueyrredón": "Av. Pueyrredón",
    "Av. Doctor Luis Gutnisky": "Av. Gutnisky", "Av. Doctor Esteban Maradona": "Av. Maradona", "Egidio Gonzalez": "Egidio González",
    "Av. Arturo Frondizi": "Av. Frondizi", "Av. Juan Bautista Cabral": "Av. Cabral",
}
ROSA = ["este", "noreste", "norte", "noroeste", "oeste", "sudoeste", "sur", "sudeste"]


def exportar_puntos_debiles(auditoria: dict) -> list[dict]:
    """Solo los que alcanzan a algún barrio; de los puentes sobre un mismo cauce queda el que el río pasa primero."""
    salida, cauces = [], set()
    puntos = json.loads((DATOS / "puntos_debiles.json").read_text(encoding="utf-8"))
    for p in sorted(puntos, key=lambda p: (p["h_entrada"], -p["lon"])):  # a igual altura, primero el de más al este: el río está de ese lado
        if not p["barrios"] or p.get("cauce") in cauces:
            continue
        if p.get("cauce"):
            cauces.add(p["cauce"])
        p["nombre"] = NOMBRE_CORTE.get(p["nombre"], p["nombre"])
        salida.append({k: p[k] for k in ("tipo", "nombre", "cauce", "lon", "lat", "h_entrada", "barrios") if p.get(k)})
        if "linea" in p and (len(p["linea"]) == 2 or p["tipo"] == "avenida"):  # los más largos se marcan solo con el punto
            salida[-1]["linea"] = [[y, x] for x, y in p["linea"]]
        if p["tipo"] == "sin confirmar":  # si está cerrado, el agua entraría recién con la altura supuesta para la defensa
            perfil = auditoria["perfiles"][auditoria["paso_sin_confirmar"]["defensa"]]
            h = altura_en_puerto(perfil["z_real_reconstruida"], perfil["lon"], perfil["lat"])
            salida[-1]["h_cerrado"] = round(float(h[np.array(perfil["sin_confirmar"]) == 1].min()), 2)
    return salida


def exportar_entradas(puntos_debiles: list[dict], calles: list, barrios_gj: dict) -> dict:
    """Por escenario, los pasos por donde entraría el agua, con un nombre que se pueda ubicar.

    En el escenario actual, un paso pegado a un punto débil es el mismo lugar: queda el punto débil."""
    def linea_utm(lon, lat):
        return sgeom.LineString(np.column_stack(to_utm.transform(lon, lat)))

    def mismo(d, p, q):
        lugar = linea_utm(*np.array(d["linea"])[:, ::-1].T) if "linea" in d else sgeom.Point(to_utm.transform(d["lon"], d["lat"]))
        parecida = abs(d["h_entrada"] - p["h_entrada"]) < 0.6 or d["tipo"] == "sin confirmar" and p["tipo"] == "defensa"
        return parecida and q.distance(lugar) < 250

    barrios = {f["properties"]["nombre"]: shapely_transform(to_utm.transform, sgeom.shape(f["geometry"])) for f in barrios_gj["features"]}
    adentro = [f["properties"]["nombre"] for f in barrios_gj["features"] if "Extramuros" not in f["properties"]["sector"]]
    vias = []
    for nombre, _, lineas in calles:
        if nombre and nombre != "Barrera":
            nombre = nombre.replace("Avenida ", "Av. ")
            for ln in lineas:
                c = np.cumsum(np.array(ln).reshape(-1, 2), axis=0) / 1e5
                vias.append((NOMBRE_CALLE.get(nombre, nombre), linea_utm(c[:, 0], c[:, 1])))
    def corto(n):
        return "Lote 4" if "(Lote 4)" in n else re.sub(r" \(.*\)", "", n)

    # Los pasos supuestos bajo una barrera mojan el mapa, pero no llevan signo: no se sabe en qué lugar está el paso
    bajo_barrera = [linea_utm(*np.array(c["linea"]).T) for c in json.loads((DATOS / "avenidas_elevadas.json").read_text(encoding="utf-8"))["cauces_abiertos"]
                    if c["nombre"].startswith("Paso bajo la barrera")]
    salida = {}
    for esc, pasos in json.loads((DATOS / "entradas_de_agua.json").read_text(encoding="utf-8")).items():
        lista = []
        for p in pasos:
            if p["tipo"] == "barrera de barrio":  # lleva una altura pareja supuesta: no se sabe en qué lugar cede
                continue
            q = sgeom.Point(to_utm.transform(p["lon"], p["lat"]))
            if p["tipo"] == "defensa" and any(q.distance(g) < 100 for g in bajo_barrera):
                continue
            debil = next((d for d in puntos_debiles if mismo(d, p, q)), None) if esc == "E2" else None
            if debil:
                debil["barrios"] += [n for n in p["barrios"] if n not in debil["barrios"]]
                continue
            calle, lejos = min(((n, g.distance(q)) for n, g in vias), key=lambda v: v[1])
            if p["tipo"] == "defensa":  # el nombre técnico de la defensa abarca varios barrios
                junto = min(adentro, key=lambda n: barrios[n].distance(q))
                nombre = f"Defensa junto a {corto(junto)}, cerca de {calle}".replace("a Barrio", "al Barrio")
            else:  # hacia el más cercano de los barrios que se mojan por acá
                hacia = min(p["barrios"], key=lambda n: barrios[n].distance(q))
                c = barrios[hacia].centroid
                rumbo = ROSA[round(np.degrees(np.arctan2(q.y - c.y, q.x - c.x)) / 45) % 8]
                nombre = f"{calle}, hacia {corto(hacia)}" if lejos < 60 else f"Terreno bajo {'en' if barrios[hacia].contains(q) else 'al'}" \
                    f"{' el' if barrios[hacia].contains(q) else ''} {rumbo} de {corto(hacia)}"
            lista.append({"nombre": nombre, **{k: p[k] for k in ("tipo", "lon", "lat", "h_entrada", "barrios")}})
        salida[esc] = lista
    return salida


def exportar_defensas(auditoria: dict) -> dict:
    """Cada defensa partida en tramos con altura medida por el láser y tramos con altura supuesta."""
    features = []
    for b in auditoria["barreras"]:
        p = auditoria["perfiles"][b["id"]]
        h = altura_en_puerto(p["z_real_reconstruida"], p["lon"], p["lat"])
        video, paso = (np.array(p.get(k, np.zeros(len(h), dtype=int))) for k in ("por_video", "sin_confirmar"))
        en_cierre, cierre = np.array(p.get("cierre", np.zeros(len(h), dtype=int))), auditoria["cierre_sin_confirmar"]
        cortes = [0, *(np.flatnonzero(np.diff(np.array(p["medido"]) + 2 * video + 4 * paso + 8 * en_cierre)) + 1).tolist(), len(h)]
        for i, j in zip(cortes[:-1], cortes[1:]):
            j2 = min(j + 1, len(h))  # un punto en común, para que la línea no se corte
            if j2 - i > 1:
                features.append({
                    "type": "Feature",
                    "properties": {"tipo": "barrera", "nombre": b["nombre"], "altura_supuesta": not p["medido"][i],
                                   **({"por_video": True} if video[i] else {}), **({"sin_confirmar": True} if paso[i] else {}),
                                   **({"cierre": True} if en_cierre[i] else {}),
                                   "h_baja": round(cierre["h_min"] if en_cierre[i] else auditoria["paso_sin_confirmar"]["h_puerto"] if paso[i] else float(h[i:j].min()), 1),
                                   "h_alta": round(cierre["h_max"] if en_cierre[i] else float(h[i:j].max()), 1)},
                    "geometry": {"type": "LineString", "coordinates": [[x, la] for x, la in zip(p["lon"][i:j2], p["lat"][i:j2])]},
                })
    for e in auditoria["estaciones_bombeo"]:
        features.append({"type": "Feature", "properties": {"tipo": "estacion_bombeo", "codigo": e["codigo"], "nombre": e["nombre"]},
                         "geometry": {"type": "Point", "coordinates": e["coords"]}})
    return {"type": "FeatureCollection", "features": features}


def exportar_paquete():
    WEB.mkdir(parents=True, exist_ok=True)
    x0, y0 = to_3857.transform(LON_MIN, LAT_MIN)
    x1, y1 = to_3857.transform(LON_MAX, LAT_MAX)

    # Resolución Web Mercator ~20 m (~18 m reales en lat 26°S): ~980 x 1282 px (óptima para RAM móvil iOS/Android)
    res_3857 = 20.0
    W = int(round((x1 - x0) / res_3857))
    H = int(round((y1 - y0) / res_3857))
    dst_transform = transform_from_bounds(x0, y0, x1, y1, W, H)

    # Coordenadas exactas de las esquinas proyectadas en WGS84 para L.imageOverlay / Canvas Mercator
    lon_w, lat_n = to_wgs_from_3857.transform(x0, y1)
    lon_e, lat_s = to_wgs_from_3857.transform(x1, y0)

    print(f"[4A] Exportando grillas Web Mercator EPSG:3857 ({W} x {H} px)...", flush=True)
    z_rel_3857 = redondear(reproyectar_a_3857(DATOS / "utm_z_rel_terreno.tif", dst_transform, W, H, resampling=Resampling.bilinear))

    rasters_b64 = {}
    total_bytes = 0
    b64_z, err_z, sz_z = codificar_webp16_base64(z_rel_3857, offset_m=10.0)
    rasters_b64["z_rel"] = b64_z
    total_bytes += sz_z
    print(f"  -> z_rel: {sz_z/1024:.1f} KB | error máx codificación = {err_z*100:.3f} cm", flush=True)

    for esc in ("E2", "E0", "E2B", "E3B"):
        # Usar nearest en H_crit para no difuminar saltos discontinuos a través de los muros de defensa!
        hc_3857 = redondear(reproyectar_a_3857(DATOS / f"utm_hcrit_{esc}.tif", dst_transform, W, H, resampling=Resampling.nearest), PASO_ALTO_M)
        b64_h, err_h, sz_h = codificar_webp16_base64(hc_3857, offset_m=10.0)
        rasters_b64[esc] = b64_h
        total_bytes += sz_h
        print(f"  -> H_crit[{esc}]: {sz_h/1024:.1f} KB | error máx codificación = {err_h*100:.3f} cm", flush=True)
        assert err_h <= 0.0101, f"Error de cuantización excesivo en {esc}: {err_h}"

    # Vector de ΔZ_remanso por fila (en metros) para reconstruir Z_terreno_IGN = Z_rel + 47.30 + dz_row[r] en el cliente
    ys_3857 = np.linspace(y1 - 0.5 * (y1 - y0) / H, y0 + 0.5 * (y1 - y0) / H, H)
    xs_mid = np.full_like(ys_3857, 0.5 * (x0 + x1))
    lons_mid, lats_mid = to_wgs_from_3857.transform(xs_mid, ys_3857)
    _, n_rows_utm = to_utm.transform(lons_mid, lats_mid)
    _, n_puerto_utm = to_utm.transform(PUERTO_LON, PUERTO_LAT)
    dz_por_fila = np.round(((n_rows_utm - n_puerto_utm) / 1000.0) * PENDIENTE_RIO_M_POR_KM, 3).tolist()

    barrios_gj = json.loads((DATOS / "barrios_formosa_capital.geojson").read_text(encoding="utf-8"))
    metricas = json.loads((DATOS / "metricas_barrios_escenarios.json").read_text(encoding="utf-8"))
    auditoria = json.loads((DATOS / "auditoria_defensas_ciudad.json").read_text(encoding="utf-8"))

    avenidas, puntos_debiles, calles = exportar_avenidas(), exportar_puntos_debiles(auditoria), exportar_calles()
    entradas = exportar_entradas(puntos_debiles, calles, barrios_gj)

    paquete = {
        "meta": {
            "titulo": "Mapa no oficial de Inundación por Barrios — Formosa Capital",
            "datum": "SRVN16 (IGN Argentina)",
            "cero_puerto_ign_m": CERO_PUERTO_IGN,
            "pendiente_rio_cm_km": 3.11,
            "puerto_coords": [PUERTO_LAT, PUERTO_LON],
            "ensamble": metricas["ensamble"],
            "grid": {
                "width": W,
                "height": H,
                "offset_m": 10.0,
                "scale": 100.0,
                "bounds_wgs84": [[round(float(lat_s), 6), round(float(lon_w), 6)], [round(float(lat_n), 6), round(float(lon_e), 6)]],
                "bounds_3857": [round(float(x0), 2), round(float(y0), 2), round(float(x1), 2), round(float(y1), 2)],
                "dz_por_fila_m": dz_por_fila,
            },
        },
        "rasters": rasters_b64,
        "barrios": barrios_gj,
        "defensas": exportar_defensas(auditoria),
        "calles": calles,
        "avenidas": avenidas,
        "puntos_debiles": puntos_debiles,
        "entradas": entradas,
        "hs_curva_m": metricas["hs_curva_m"],
        "escenarios": metricas["escenarios"],
        "rutas_ingreso_E2": metricas["rutas_ingreso_E2"],
    }

    guardar_paquete(paquete)
    print(f"[4B] Imágenes sin codificar en base64: {total_bytes / 1e6:.2f} MB. Si cambiaron los datos, cambiar el ?v= de datos_mapa_ciudad.js en la página.", flush=True)


if __name__ == "__main__":
    exportar_paquete()

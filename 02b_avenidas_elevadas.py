"""Fase 2B: altura de la calzada de todas las avenidas y rutas de la ciudad.

El modelo de terreno (30 m) las aplana: en la Circunvalación marca entre 1,3 y 2,3 m menos que el láser ICESat-2 y en
Napoleón Uriburu 1,6 m menos. Acá se arma el perfil de cada calzada con el láser donde la cruza y, en el resto, con el
terreno corregido del paso 01b suavizado a lo largo (una calzada no tiene pozos de un metro). Se anotan también los
pasos por donde el agua puede atravesarlas (viaductos, puentes, alcantarillas y bajo nivel de OpenStreetMap) y los cauces
que el terreno muestra tapados.

Salida: datos/avenidas_elevadas.json, que usa el paso 03.
"""
from __future__ import annotations

import importlib
import json
from pathlib import Path

import numpy as np
import rasterio
import shapely
from pyproj import Transformer
from shapely.geometry import LineString, box
from shapely.ops import substring, unary_union

DATOS = Path(__file__).resolve().parent / "datos"
CERO_PUERTO_IGN = 47.30
PASO_M = 20.0
RADIO_CRUCE_M = 30.0        # largo de calzada que se junta en cada cruce del láser
MIN_FOTONES = 10
DISTANCIA_INTERPOLA_M = 1200.0
AJUSTE_SIN_LASER_M = 1.3    # menor diferencia láser - terreno medida en la Circunvalación
ALCANCE_LASER_M = 300.0     # hasta dónde vale un cruce del láser en una avenida sin terraplén parejo
JERARQUIA = ("trunk", "primary", "secondary", "tertiary")
# Sin cruces del láser y con el terreno de 30 m alisado. Vialidad Provincial informó 11,50 m para la defensa en San Jorge y
# Parque Industrial (3/4/2016), la cifra oficial más baja de ese sector. Metros en el puerto
ALTURA_OFICIAL = {"Avellaneda": 11.50}
# Cauces abiertos que el terreno de 30 m tapa: id de OpenStreetMap, nombre y altura del fondo en metros del puerto por tramo
# (hasta qué distancia del comienzo), medida con el láser
CAUCES = [
    ((762133923,), "Arroyo El Pucú", ((650, 9.6), (1000, 9.3), (1300, 8.8), (1700, 8.1), (4200, 7.4))),
    ((158621296, 565904846, 565904838, 565904840, 565904848), "Canal de 8 de Octubre y 20 de Julio", ((9999, 7.15),)),
    ((331572576,), "Riacho San Hilario", ((99999, 6.0),)),
    ((693642822,), "Riacho San Hilario", ((99999, 6.1),)),
    ((709930872,), "Riacho San Hilario", ((1200, 6.2), (99999, 8.2))),
    ((709930871, 693641902), "Riacho San Hilario", ((99999, 8.5),)),
]
# Pasos de agua bajo una calle que no figuran en OpenStreetMap: nombre, altura del fondo en metros del puerto y trazado (lon, lat)
CAUCES_DIBUJADOS = [
    # Al este de la Ruta 11 el láser mide una zanja con el fondo entre 9,1 y 9,4 m, a la que el terreno le pone un tapón de 11,2 m en
    # la rotonda. El 28/12/2026, con el río entre 10,3 y 10,4 m, dos vecinos contaron que el agua entraba al barrio por ahí
    ("Zanja de Luján, bajo la Av. Constitución", 9.3, [[-58.19308, -26.14092], [-58.19274, -26.14129], [-58.19235, -26.14167], [-58.19196, -26.14205]]),
    # En las imágenes satelitales, al norte de esta calle hay agua con 9,28, 9,70 y 9,72 m, y no con 9,08 m
    ("Paso bajo el acceso a Juan Pablo II", 9.25, [[-58.19320, -26.14230], [-58.19319, -26.14260], [-58.19316, -26.14285]]),
    # Supuesto: el 25 y el 26/12/2026, con el río entre 9,87 y 10,1 m, un video, dos vecinos y El Comercial mostraron agua en San Juan 1, y
    # el radar la ve entre las dos barreras desde el 24/12. Nadie contó que la de afuera se rompiera: el agua pasaría por debajo
    ("Paso bajo la barrera de San Juan 1", 9.9, [[-58.20310, -26.15890], [-58.20254, -26.15922], [-58.20210, -26.15960]]),
]
# Calles altas que rodean un barrio y hacen de barrera, sin medir y fuera del Plano N° 5: barrio, metros del puerto y trazado.
# Fachini se ve seco en las imágenes con el río en 9,28 m (2014), 9,72 m (2016) y 9,70 m (2019); el agua entró la noche del
# 26/12/2026, con 10,15 m: esa es la altura que lleva. Al este cierra por donde llegaba el agua en 2019
BARRERAS_DE_BARRIO = [
    ("Fachini", 10.15, [[-58.19626, -26.15732], [-58.19620, -26.15715], [-58.19611, -26.15701], [-58.19591, -26.15690], [-58.19556, -26.15683],
                        [-58.19541, -26.15676], [-58.19551, -26.15664], [-58.19559, -26.15645], [-58.19563, -26.15618], [-58.19565, -26.15591],
                        [-58.19560, -26.15575], [-58.19540, -26.15570], [-58.19495, -26.15567], [-58.19480, -26.15577], [-58.19470, -26.15592],
                        [-58.19460, -26.15610], [-58.19420, -26.15609], [-58.19390, -26.15606], [-58.19360, -26.15609], [-58.19330, -26.15613],
                        [-58.19315, -26.15625], [-58.19291, -26.15639], [-58.19256, -26.15648]]),
]
# Bañados que se juntan con el río afuera de la malla: el agua entra por el borde desde esa altura del puerto. En el del este del
# Circuito Cinco el láser mide el suelo entre 9,0 y 9,3 m, y las imágenes satelitales de otras crecidas dan lo mismo: con 9,08 m
# (21/6/2019) tenía agua una quinta parte y con 9,28 m (19/7/2014), tres cuartas partes
ENTRADAS_POR_BORDE = [
    {"nombre": "Bañado al este del Circuito Cinco", "h_entrada": 9.15, "linea": [[-58.12533, -26.12775], [-58.12540, -26.13573]]},
]

to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32721", always_xy=True)
to_wgs = Transformer.from_crs("EPSG:32721", "EPSG:4326", always_xy=True)

# Más altas que sus dos lados según el láser: id, nombre visible, nombres en OSM, filtro de etiquetas, recuadro (lon/lat)
AVENIDAS = [
    ("circunvalacion", "Av. Circunvalación (RN 11)", ("Ruta Nacional 11 Juan de Garay", "Ruta Nacional 11"),
     lambda t: t["highway"] == "trunk", (-58.2380, -26.2225, -58.1800, -26.1270)),
    ("gutnisky", "Av. Gutnisky", ("Avenida Doctor Luis Gutnisky",),
     lambda t: t["highway"] == "primary" and t.get("oneway") == "no", (-58.2125, -26.1980, -58.1925, -26.1900)),
    ("constitucion", "Av. Constitución", ("Avenida Constitución",),
     lambda t: t["highway"] == "primary", (-58.1930, -26.1425, -58.1590, -26.1300)),
    ("maradona", "Av. Maradona", ("Avenida Doctor Esteban Maradona",),
     lambda t: t["highway"] == "secondary" and t.get("oneway") == "no", (-58.1764, -26.1570, -58.1640, -26.1520)),
    ("frondizi", "Av. Frondizi", ("Avenida Arturo Frondizi",),
     lambda t: t["highway"] == "secondary", (-58.2060, -26.2060, -58.2010, -26.2030)),
]
# Más alta que un solo lado: va por el borde de la barranca, con el bañado al sur
AVENIDAS_BORDE = [
    ("uriburu", "Av. Napoleón Uriburu", ("Avenida Napoleón Uriburu", "Avenida Napoleón Uriburu Este"),
     lambda t: t["highway"] == "secondary", (-58.1820, -26.1980, -58.1560, -26.1880)),
]
# Terraplén alto que cruza el bañado: el terreno de 30 m no lo ve (marca 6 a 9 m del puerto) y el láser mide 11,7 a 12,1 m
# en sus dos extremos. Entre el puente del riacho y la rotonda no hay cruces y se supone parejo.
AVENIDAS_BANADO = [
    ("costanera", "Av. Costanera", ("Avenida Costanera",),
     lambda t: t["highway"] in JERARQUIA, (-58.1630, -26.1772, -58.1445, -26.1712)),
]


def cargar_vias(ids=None):
    elementos = json.loads((DATOS / "osm_formosa_ciudad_completa.json").read_text(encoding="utf-8"))["elements"]
    for w in elementos:
        if w.get("type") == "way" and len(w.get("geometry") or []) > 1 and (ids is None or w["id"] in ids):
            lon, lat = [p["lon"] for p in w["geometry"]], [p["lat"] for p in w["geometry"]]
            yield w.get("tags", {}), LineString(np.column_stack(to_utm.transform(lon, lat)))


def cauces_abiertos():
    """Tramos de cauce con la altura del fondo, para que el paso 03 los abra en el terreno."""
    salida = []
    for ids, nombre, fondos in CAUCES:
        for _, linea in cargar_vias(ids):
            desde = 0.0
            for hasta, h in fondos:
                if desde < linea.length:
                    lon, lat = to_wgs.transform(*np.array(substring(linea, desde, min(hasta, linea.length)).coords).T)
                    salida.append({"nombre": nombre, "h_fondo": h, "linea": np.round(np.column_stack([lon, lat]), 6).tolist()})
                desde = hasta
    return salida + [{"nombre": nombre, "h_fondo": h, "linea": linea} for nombre, h, linea in CAUCES_DIBUJADOS]


def muestrear(ds, banda, x, y, radio=0):
    """Máximo del ráster alrededor de cada punto UTM."""
    pasos = (-radio, 0, radio) if radio else (0,)
    capas = []
    for dx in pasos:
        for dy in pasos:
            punto = (x + dx, y + dy) if ds.crs.is_projected else to_wgs.transform(x + dx, y + dy)
            filas, cols = rasterio.transform.rowcol(ds.transform, *punto)
            capas.append(banda[np.array(filas), np.array(cols)])
    return np.max(capas, axis=0)


def mediana_movil(v, n=7):
    return np.array([np.median(v[max(0, i - n // 2): i + n // 2 + 1]) for i in range(len(v))])


def laser_en_calzada(linea, d, z_terreno, fotones, sobre_terreno=3.5):
    """Altura de la calzada en los puntos con cruce del láser; vacío en los demás."""
    z_laser = np.full(len(d), np.nan)
    cerca = fotones[shapely.dwithin(shapely.points(fotones[:, 0], fotones[:, 1]), linea, 7.0)]
    if len(cerca):
        pos = shapely.line_locate_point(linea, shapely.points(cerca[:, 0], cerca[:, 1]))
        for i, di in enumerate(d):
            z = cerca[np.abs(pos - di) < RADIO_CRUCE_M, 2]
            z = z[(z > z_terreno[i] - 1.0) & (z < z_terreno[i] + sobre_terreno)]
            if len(z) >= MIN_FOTONES:
                z_laser[i] = np.percentile(z, 60)
    return z_laser


def perfil_calzada(linea, fotones, terreno, corregido, superficie=None, terraplen=True, banado=False, sobre_terreno=3.5):
    """Altura de la calzada cada 20 m. En las avenidas con terraplén parejo, el láser vale entre cruces cercanos y,
    lejos, se le suma al terreno la diferencia medida; en la ruta (sin edificios encima) se usa también el modelo de
    superficie Copernicus. En el terraplén del bañado, el láser vale de punta a punta. En las demás, manda el terreno corregido y el láser solo cerca de cada cruce."""
    d = np.append(np.arange(0, linea.length, PASO_M), linea.length)
    p = shapely.line_interpolate_point(linea, d)
    x, y = shapely.get_x(p), shapely.get_y(p)
    z_terreno = muestrear(*terreno, x, y)
    z_corregido = mediana_movil(muestrear(*corregido, x, y))
    z_laser = laser_en_calzada(linea, d, z_terreno, fotones, sobre_terreno)
    medidos = np.flatnonzero(~np.isnan(z_laser))
    if banado and len(medidos):
        return x, y, np.maximum(z_corregido, np.interp(d, d[medidos], z_laser[medidos])), z_terreno, ~np.isnan(z_laser)
    if not terraplen:
        z = z_corregido
        if len(medidos):
            distancia = np.abs(d[:, None] - d[medidos][None])
            peso = np.exp(-distancia.min(axis=1) / ALCANCE_LASER_M)
            z = z + peso * np.interp(d, d[medidos], z_laser[medidos] - z_corregido[medidos])
        return x, y, z, z_terreno, ~np.isnan(z_laser)
    z = np.maximum(z_terreno + AJUSTE_SIN_LASER_M, z_corregido) if superficie is not None else z_corregido.copy()
    if superficie is not None:
        z = np.maximum(z, mediana_movil(muestrear(*superficie, x, y, 25)))
    for i in range(len(d) if len(medidos) else 0):
        sig, ant = medidos[medidos >= i], medidos[medidos <= i]
        if len(sig) and len(ant) and d[sig[0]] - d[ant[-1]] < DISTANCIA_INTERPOLA_M:
            z[i] = np.interp(d[i], d[medidos], z_laser[medidos])
        elif superficie is None:
            j = medidos[np.argmin(np.abs(medidos - i))]
            z[i] = max(z[i], z_terreno[i] + z_laser[j] - z_terreno[j])
    return x, y, z, z_terreno, ~np.isnan(z_laser)


def unir(lineas):
    u = shapely.line_merge(unary_union(lineas))
    return list(u.geoms) if hasattr(u, "geoms") else [u]


def main():
    defensas = importlib.import_module("02_auditoria_defensas_ciudad")
    fot = defensas.leer_fotones()
    fotones = fot[["e_utm", "n_utm", "z_srvn16"]].to_numpy()
    vias = list(cargar_vias())
    calles = shapely.STRtree([g for t, g in vias if t.get("highway") in JERARQUIA])
    fotones = fotones[np.unique(calles.query(shapely.points(fotones[:, :2]), predicate="dwithin", distance=7.0)[0])]
    with rasterio.open(DATOS / "dem_formosa_calibrado_srvn16.tif") as ds:
        terreno = (ds, ds.read(1) + defensas.AJUSTE_MODELOS_M)
    with rasterio.open(DATOS / "dsm_copernicus_calibrado_srvn16.tif") as ds:
        superficie = (ds, ds.read(1) + defensas.AJUSTE_MODELOS_M)
    with rasterio.open(DATOS / "utm_terreno_laser.tif") as ds:
        corregido = (ds, ds.read(1))

    def tramo(linea, **opciones):
        x, y, z, zt, con_laser = perfil_calzada(linea, fotones, terreno, corregido, **opciones)
        lon, lat = to_wgs.transform(x, y)
        return {"lon": np.round(lon, 6).tolist(), "lat": np.round(lat, 6).tolist(), "z": np.round(z, 2).tolist(),
                "z_terreno": np.round(zt, 2).tolist(), "laser": con_laser.astype(int).tolist()}

    bajo_nivel = [g for t, g in vias if t.get("tunnel") == "yes" and t.get("highway")]

    cauces = [(t.get("name", "Canal"), g) for t, g in vias if t.get("waterway") in ("river", "stream", "canal", "drain")]
    avenidas, pasos, usadas = [], [], []
    borde, banado = {a[0] for a in AVENIDAS_BORDE}, {a[0] for a in AVENIDAS_BANADO}
    for aid, nombre, nombres_osm, filtro, (lo0, la0, lo1, la1) in AVENIDAS + AVENIDAS_BORDE + AVENIDAS_BANADO:
        (x0, y0), (x1, y1) = to_utm.transform(lo0, la0), to_utm.transform(lo1, la1)
        zona = box(x0, y0, x1, y1)
        propias = [(t, g.intersection(zona)) for t, g in vias if t.get("name") in nombres_osm and "highway" in t and filtro(t) and g.intersects(zona)]
        usadas += [g for _, g in propias]
        # Los puentes cortos quedan en la línea para interpolar la altura; el paso 03 los abre después
        elevadas = unir([g for t, g in propias if t.get("bridge") != "viaduct" and not g.is_empty])
        for tipo, valores in (("viaducto", ("viaduct",)), ("puente", ("yes",))):
            for g in unir([g for t, g in propias if t.get("bridge") in valores] or [LineString()]):
                if not g.is_empty:
                    pasos.append((aid, nombre, tipo, g))
        for g in bajo_nivel:
            if any(g.distance(e) < 15 for e in elevadas):
                pasos.append((aid, nombre, "bajo nivel", g))
        tramos = []
        for linea in elevadas:
            if linea.is_empty or linea.length < 30:
                continue
            # Los terraplenes del bañado y el de la ruta en el valle de El Pucú pasan 4 m o más por arriba del terreno
            sobre = {"costanera": 7.0, "circunvalacion": 5.0}.get(aid, 3.5)
            tramos.append(tramo(linea, superficie=superficie if aid == "circunvalacion" else None, terraplen=aid not in borde, banado=aid in banado, sobre_terreno=sobre))
        z = np.concatenate([t["z"] for t in tramos])
        zt = np.concatenate([t["z_terreno"] for t in tramos])
        laser = np.concatenate([t["laser"] for t in tramos]).astype(bool)
        avenidas.append({"id": aid, "nombre": nombre, "borde": aid in borde, "z_mediana": round(float(np.median(z)), 2),
                         "h_puerto_mediana": round(float(np.median(z)) - CERO_PUERTO_IGN, 2),
                         "sobre_terreno_m": round(float(np.median((z - zt)[laser])), 2) if laser.any() else None,
                         "puntos_laser": int(laser.sum()), "tramos": tramos})
        print(f"  {nombre}: {len(tramos)} tramos, {sum(len(t['z']) for t in tramos) * PASO_M / 1000:.1f} km de calzada, "
              f"mediana {np.median(z):.2f} m IGN (p10 {np.percentile(z, 10):.2f}), {int(laser.sum())} puntos con láser, "
              f"láser - terreno {avenidas[-1]['sobre_terreno_m']} m", flush=True)

    # Las demás avenidas: casi todas van a nivel, pero el terreno de 30 m les inventa pozos por donde pasaría el agua
    hechas = unary_union(usadas).buffer(1.0)
    malla = box(*corregido[0].bounds).buffer(-50)
    por_nombre = {}
    for t, g in vias:
        if t.get("highway") in JERARQUIA and not t.get("bridge") and not t.get("tunnel"):
            por_nombre.setdefault(t.get("name", ""), []).append(g.difference(hechas).intersection(malla))
    calzadas = []
    for nombre, gs in por_nombre.items():
        for t in (tramo(g, terraplen=False) for g in unir(gs) if g.length > 30):
            if nombre == "Avenida Ribereña":  # al norte del puente, las dos manos llevan la altura estimada por el video
                t["z"] = np.round(np.fmax(t["z"], defensas.cota_por_video("B10_Camino_Norte", t["lon"], t["lat"])), 2).tolist()
            if nombre in ALTURA_OFICIAL:
                y = to_utm.transform(t["lon"], t["lat"])[1]
                t["z"] = np.round(np.maximum(t["z"], defensas.cota_ign(ALTURA_OFICIAL[nombre], y)), 2).tolist()
            calzadas.append(t)
    print(f"  Otras avenidas y rutas: {sum(len(t['z']) for t in calzadas) * PASO_M / 1000:.0f} km de calzada, "
          f"{sum(map(sum, (t['laser'] for t in calzadas)))} puntos con láser")

    # Puentes y alcantarillas de esas avenidas. El de la Av. Ribereña sobre el riacho es común, sin compuertas
    for t, g in vias:
        if t.get("highway") not in JERARQUIA or not g.within(malla) or any(g.distance(q[3]) < 1 for q in pasos):
            continue
        cruces = [c for _, c in cauces if c.crosses(g)]
        if cruces:
            nombre = t.get("name", "Ruta").replace("Avenida", "Av.")
            aid = {"Av. Ribereña": "ribereña", "Av. Costanera": "costanera"}.get(nombre, nombre)
            en_puente = t.get("bridge") == "yes"
            pasos.append((aid, nombre, "puente" if en_puente else "alcantarilla",
                          g if en_puente else g.intersection(cruces[0].buffer(20.0))))

    def lonlat(g):
        return np.round(np.column_stack(to_wgs.transform(*np.array(g.coords).T[:2])), 6).tolist()

    # Las dos manos de una avenida cuentan como un solo paso
    grupos = []
    for aid, nombre, tipo, g in pasos:
        previo = next((q for q in grupos if q["avenida"] == aid and q["tipo"] == tipo and q["geom"][0].distance(g) < 100), None)
        if previo:
            previo["geom"].append(g)
        else:
            grupos.append({"avenida": aid, "nombre": nombre, "tipo": tipo, "geom": [g]})
    for q in grupos:
        geom = q.pop("geom")
        q["lineas"] = [lonlat(g) for g in geom]
        q["cauces"] = []
        for rio, cauce in cauces:
            if q["tipo"] in ("puente", "alcantarilla") and any(cauce.crosses(g) for g in geom):
                recorte = cauce.intersection(geom[0].centroid.buffer(150))
                q["cauce"] = rio
                q["cauces"] += [lonlat(p) for p in getattr(recorte, "geoms", [recorte]) if p.distance(geom[0]) < 30]
        lon, lat = np.concatenate(q["lineas"]).mean(axis=0)
        q["centro"] = [round(float(lon), 6), round(float(lat), 6)]
        print(f"  paso: {q['nombre']}, {q['tipo']}, {q.get('cauce', '-')}, en {lat:.4f}, {lon:.4f}")
    salida = {"avenidas": avenidas, "calzadas": calzadas, "pasos": grupos, "cauces_abiertos": cauces_abiertos(), "entradas_por_borde": ENTRADAS_POR_BORDE,
              "barreras_de_barrio": [{"barrio": barrio, "h_puerto": h, "linea": linea} for barrio, h, linea in BARRERAS_DE_BARRIO]}
    (DATOS / "avenidas_elevadas.json").write_text(json.dumps(salida, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()

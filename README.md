# Mapa no oficial de inundación por barrios — Ciudad de Formosa

Estima en qué barrios de la ciudad de Formosa **entraría el agua del río Paraguay** según la altura en el hidrómetro del puerto. Es un trabajo personal, no oficial. Ante una emergencia valen los avisos de Defensa Civil (103), Bomberos y Prefectura (106).

**No muestra** agua de lluvia, lagunas internas, filtraciones ni bombas detenidas. En diciembre de 2026 hubo casas con agua en Bernardino Rivadavia (Lote 4) por esas causas, con el río todavía por debajo de la altura a la que entraría directamente.

## Uso

Está publicado en **<https://santidkk-adkx.github.io/rio-formosa/mapa/>**. También se puede bajar el repositorio y abrir [`web/mapa_inundacion_formosa.html`](web/mapa_inundacion_formosa.html). Con internet arranca en la altura de hoy y el control recorre, día por día, el pronóstico de la última corrida de [prediccion-rio-formosa](https://github.com/santidkk-adkx/prediccion-rio-formosa); sin internet funciona igual, con la altura que elijas. En cada fecha se marcan los lugares por donde entraría el agua.

Las calles (OpenStreetMap) van dentro del archivo: las avenidas se ven siempre y las demás, con sus nombres, al acercarse.

## Escenarios

- **Defensas actuales (E2):** terraplenes existentes con altura estimada y los huecos donde no hay barrera.
- **Sin defensas (E0):** solo el terreno.
- **Huecos tapados (E2B):** como el primero, pero cerrando los huecos; el agua solo pasa por encima de los terraplenes.
- **Diseño oficial (E3B):** anillo cerrado a 59,00 m IGN = 11,70 m en el puerto (Ordenanza 6959, Plano N° 5).

## Qué tan confiable es

- **Alturas:** se muestran como rango (10 a 90 % de 40 corridas). Cada corrida suma un error de cota según de dónde sale la altura (0,17 m en defensas medidas; 0,25 m en calzadas con láser cerca, defensas supuestas y terreno a menos de 60 m del láser; 0,40 m en el resto; `datos/utm_error_terreno.tif` y `datos/calidad_terreno.json`), correlacionado a unos 90 m (supuesto), y un cero de escala entre 47,25 y 47,35 m: el oficial provisorio es 47,30 m, y el agua del río medida por ICESat-2 en 15 fechas, menos la lectura del puerto, da 47,35 m.
- **Sistema de alturas:** el láser da alturas sobre el elipsoide. Se pasan a SRVN16 con la ondulación del geoide en el punto fijo NODAL 202 del IGN (17,611 m; antes se usaba 17,423 m, que dejaba todo 19 cm alto). Contra 15 puntos fijos del IGN, el terreno corregido queda en promedio 6 cm más bajo.
- **Control con crecidas:** comparado con 25 imágenes de Sentinel-2 y Landsat 8 de 2014, 2016, 2018, 2019 y diciembre de 2026 (río entre 7,7 y 9,9 m). Afuera de las defensas, en la franja donde el cálculo pone la llegada del agua a menos de 1,2 m de la altura de ese día, coincide el 74 % de los puntos, con el mismo peso para los mojados y los secos. Más arriba de 9,9 m no hay imágenes sin nubes. El agua bajo la vegetación casi no se ve desde el satélite: por eso las imágenes se usan para controlar y para encontrar cauces que faltan, no para cambiar la altura del terreno. Se probó, y donde el láser mide el suelo lo empeoraba.
- **Terreno:** FABDEM (radar de 2011 a 2015) alisa barrancas, terraplenes y avenidas. `01b_terreno_con_laser.py` lo corrige con unas 210 líneas de láser ICESat-2 de 2018 a 2026, y a menos de unos 100 m de cada línea lo ajusta a lo medido ahí. En la ciudad, validado por bloques de 1,2 km sin láser: el error cuadrático baja de 1,15 a 0,82 m en barrios y de 1,14 a 0,72 m en avenidas; a menos de 60 m de una línea, a 0,68 y 0,51 m. En los alrededores (Villa del Carmen, Nueva Pompeya y los bordes del mapa), de 0,64 a 0,50 m, y a 0,35 m cerca de una línea.
- **Cauces tapados:** el arroyo El Pucú aguas arriba de la Circunvalación, el canal entre 8 de Octubre y 20 de Julio y el riacho San Hilario, que pasa por Villa del Carmen, no aparecen en el terreno de 30 m. Se abren con la altura del fondo o del agua en época seca que midió el láser (`CAUCES` en el paso 02b). Con el San Hilario abierto, el agua llega a Villa del Carmen con unos 9,5 m; el 23/12/2026, con 9,53 m, [Diario Opinión](https://www.diariopinion.com.ar/12313-el-rio-paraguay-alcanzo-los-953-metros-en-formosa-y-el-ina-advierte-que-seguira-creciendo-por-dos-semanas) ya contaba que había desbordado sobre el barrio. Dos pasos bajo una calle se dibujan a mano (`CAUCES_DIBUJADOS`): la zanja al este de la Ruta 11 en Luján, con el fondo medido entre 9,1 y 9,4 m, y el acceso a Juan Pablo II, donde las imágenes de 2014, 2016 y 2019 muestran agua que el terreno frenaba.
- **Bañado al este del Circuito Cinco:** se junta con el río afuera de la malla, así que el agua entra por el borde del mapa (`ENTRADAS_POR_BORDE` en el paso 02b) desde 9,15 m en el puerto. El láser mide ahí el suelo entre 9,0 y 9,3 m; en las imágenes, con 9,08 m tenía agua una quinta parte y con 9,28 m, tres cuartas partes.
- **Terraplenes:** trazado del Plano N° 5, ubicado por coincidencia de calles con OpenStreetMap (`plano5.py`, diferencia típica 11 m) y revisado sobre imágenes aéreas. Alturas no relevadas en el lugar: salen de los cruces del láser con cada terraplén (unos 19 de 28 km; 36 cruces, mediana 12,0 m del puerto); en B8 oeste, B7 y otros tramos se supone 11,85 m del puerto, que cuatro de cada cinco cruces alcanzan. Un sector bajo entre dos cruces puede no verse. Vialidad Provincial informó [en abril de 2016](https://www.formosa.gob.ar/noticia/19516/52/optimismo_en_que_la_crecida_del_rio_paraguay_no_alcance_niveles_historicos) entre 11,5 y 12 m según el sector (10,5 m en un tramo de San Antonio) y [en agosto de 2026](https://agenfor.com.ar/2026/08/funcion-protocolos-establecidos-y-trabajos-preventivos-de-la-dpv-ante-la-llegada-de-el-nino/), 12 m en toda la traza. En B11 (Zambrini) el plano dibuja una defensa, pero el láser ve el terreno natural, a 57,7 m. La "defensa interior Santa Rosa" que figuraba antes se sacó: en la imagen y en el láser son calles y casas.
- **Explanada del puerto de cargas:** la defensa de Lote 4 la cruza. El láser la midió entre 11,0 y 11,3 m del puerto en 2021, 2023 y febrero de 2026, cerca de 1 m menos que a los costados. Una foto que publicó Diario Ahora Litoral el 28/12/2026 muestra ahí una barrera provisoria de bolsones cubiertos con plástico, sin que se vea su altura ni si llega de punta a punta. Mientras no se confirme (`PASO_SIN_CONFIRMAR` en el paso 02), el escenario actual la toma cerrada, la mitad de las corridas del ensamble la toma abierta y la página la marca aparte. Para tomarla abierta hay que poner su altura en `z_real_reconstruida`, en `datos/auditoria_defensas_ciudad.json`.
- **San Juan Bautista – Parque Industrial:** el plano no muestra un terraplén. La defensa seguiría por la Av. Avellaneda, sin cruces del láser: lleva los 11,5 m que informó Vialidad en 2016 (`ALTURA_OFICIAL` en el paso 02b).
- **Norte (B6 a B8):** los terraplenes se calcaron de la ortoimagen, porque lo construido difiere hasta 80 m del plano. Incluye uno nuevo entre San Juan y San Antonio que no figura en el plano. Al este de San Juan se ve otro camino alto que no se incluyó por no poder confirmarlo.
- **Fachini:** la calle que rodea el barrio hace de barrera. No figura en el plano ni la cruza el láser. Las imágenes muestran el barrio seco con el río en 9,28 m (19/7/2014), 9,72 m (14/1/2016) y 9,70 m (6/6/2019), y el agua entró la noche del 26/12/2026 ([Diario Opinión](https://www.diariopinion.com.ar/12329-se-rompio-una-barrera-de-contencion-en-el-barrio-fachini-y-provoco-el-anegamiento-de-decenas-de-viviendas)), con 10,15 m. El modelo usa esa altura (`BARRERAS_DE_BARRIO` en el paso 02b). Reemplazar cuando haya una medición.
- **Avenidas elevadas:** `02b_avenidas_elevadas.py` mide la calzada con ICESat-2 (Circunvalación +1 a +2 m y Gutnisky +0,6 m sobre las colectoras; también Constitución, Maradona, Frondizi y el borde alto de Napoleón Uriburu; el terraplén de la Costanera en el bañado, a unos 11,7 m del puerto, con 1,2 km sin medir entre el puente del riacho y la rotonda, donde se supone parejo) y guarda los puentes y el viaducto por donde pasa el agua. Las demás avenidas y calles principales entran al modelo con la altura de su calzada.
- **Av. Ribereña, al norte del puente del riacho:** sin cruces del láser. Lleva unos 9,9 m del puerto (`ALTURA_POR_VIDEO` en el paso 02), estimados con un video del 23/12/2026 (agua a 20 a 50 cm de la calzada con 9,48 m en el puerto). Reemplazar cuando haya una medición.
- **Riacho Formosa:** abierto al río en el puente de la Av. Ribereña, que es un puente común, sin compuertas (confirmado el 22/12/2026). El de la Circunvalación sobre el arroyo El Pucú también.
- **Puntos débiles:** `datos/puntos_debiles.json`; altura de entrada de cada corte, abriendo uno por vez. El de tipo `sin confirmar` se marca en amarillo, y en rojo recién con la altura que lo pasaría cerrado.
- **Entradas de agua:** `datos/entradas_de_agua.json`; en cada escenario, los umbrales que al ser superados llenan al menos 3 hectáreas de barrio más bajo que ellos. Con los puntos débiles forman las alertas del mapa.
- **Circuito Cinco:** no figura ningún terraplén en el plano ni se ve en las imágenes; no se modela ninguno.
- **Villa Hermosa – San José Obrero:** la defensa no es continua. Son dos terraplenes que suben al norte, con un bañado abierto al río entre ellos (Plano N° 5, ortoimagen y Sentinel-2 del 17/05/2019).
- **Barrios:** no hay límites oficiales digitales de toda la ciudad. Cada barrio crece por manzanas enteras desde los puntos donde está escrito su nombre en los planos N° 1 y N° 5 del Código Urbanístico (`datos/rotulos_barrios_municipal.json`, leídos a mano) y desde su punto en OpenStreetMap, y se frena en avenidas, vías, terraplenes y las calles que separan los lotes rurales municipales. Son aproximados. Donde los dos planos no coinciden (San Juan, El Quebranto) se usan los dos rótulos. El Registro Nacional de Barrios Populares (`datos/renabap_formosa.geojson`) es oficial pero tiene solo una parte: se usa para los barrios que faltan en los planos (`RECORTES` en el paso 01). De ahí salen El Quebrachito, Fachini, Laura Vicuña y el nombre del Lote 148. Al oeste de Av. 12 de Octubre la ciudad creció de a un lote rural entero, así que los barrios se dibujan con las avenidas que separan esos lotes (`CONTORNOS_OESTE`): La Nueva Formosa son los lotes 131, 132, 149 y 150, hasta la Ruta 11; La Paulina, que desde noviembre de 2025 se llama Aires del Sur, el 133; Nueva Italia, el 168; y Don Atlántico, el 167. El Lote 115, que figuraba ahí como barrio, es el aeropuerto. Virgen de Itatí son dos barrios, I y II, separados por la Circunvalación. 6 de Enero son las manzanas al sur de Av. Cánepa y al este del canal, donde está la EPEP N° 481. Ricardo Balbín son las cuatro manzanas entre Av. Néstor Kirchner, Misiones, Junín y la Circunvalación, según las calles que nombran las notas de la Municipalidad; el "Balbín" que los planos escriben al norte de la Circunvalación es un nombre viejo y esa franja figura como Facundo Quiroga. Liborsi son las manzanas entre la Ruta 11 y Av. Néstor Kirchner, aunque los planos escriben ahí "El Pucú" (la Municipalidad también pone "El Pucú (ex Liborsi)"); El Pucú son las que están cruzando la ruta, entre Atilio Cabrera y la defensa, donde la Municipalidad ubica José M. Uriburu y Emilio Mancebo, y la Provincia, el centro de salud del barrio. Illia I y II van juntos, al norte de Av. Kirchner, porque ninguna fuente dice en qué calle termina cada uno. La barrera de Fachini no está en el plano ni medida: el modelo no la tiene y la ficha del barrio lo dice. Lisbel Rivira quedó donde lo ubica OpenStreetMap: el Plano N° 1 lo escribe sobre Urbanización España. La Virgen Niña y C.P.S. figuran en el Plano N° 1, pero quedan dentro de Illia I y II y Emilio Tomás; el rótulo "Eva Perón" del lote 8 bis no se usó porque ahí OpenStreetMap y el Plano N° 5 ponen República Argentina.

## Confirmado por noticias

`reportes.json`, al lado de la página publicada (repositorio [rio-formosa](https://github.com/santidkk-adkx/rio-formosa), carpeta `mapa/`), lista barrios con agua y puntos críticos publicados por dos medios locales distintos o un organismo oficial. El mapa los dibuja en rosa, aparte de lo calculado, con fecha y enlaces. Se actualiza una vez por día y no está en este repositorio; sin él, el mapa muestra solo lo calculado. `python validar_reportes.py RUTA/reportes.json` revisa esas reglas y sale con error si alguna no se cumple. La página deja de mostrar un reporte a los 4 días sin noticias nuevas. Los videos de redes (tipo `video`) se cargan solo a mano y salen aparte, con borde punteado y como sin confirmar. Un punto que no es un barrio, como una avenida (tipo `lugar`), también se carga a mano: le alcanza un medio de la lista si el autor lo dio por confirmado, y la ficha dice que es uno solo.

## Avisos de la gente

Cada punto débil y cada barrio tienen un botón que abre un formulario de Google con el lugar y lo que pasa ya elegidos (`FORMULARIO` en la página). La explanada del puerto no tiene opción propia: manda el aviso con el nombre del barrio. La ficha de la Av. Ribereña tiene otro, para decir cuánto le falta al agua o si ya pasó. Las opciones del formulario tienen que decir lo mismo que el mapa: si cambia el nombre de un punto débil o de un barrio, hay que cambiarlo también en el formulario.

## Reportes de vecinos

Quien mira el mapa puede marcar un punto, decir qué pasa y sumar el enlace a una publicación con video. Lo manda desde un formulario de Google (`FORM_REPORTE` en la página), que guarda todo en una planilla privada. Nada se publica solo: cada envío se revisa y los aprobados se escriben en `reportes_gente.json`, al lado de la página publicada. `python validar_reportes_gente.py RUTA/reportes_gente.json` controla lugar, fecha, enlace, repetidos y que no haya teléfonos ni correos. En el mapa salen como globos blancos, sin confirmar, y se borran a los 4 días. El tipo "Dicen que acá no hay agua" no está en el formulario: se carga a mano y sale con una tilde.

Se apagan con `interruptor_reportes.json`, en la misma carpeta de [rio-formosa](https://github.com/santidkk-adkx/rio-formosa/blob/main/mapa/interruptor_reportes.json): `recibir` en `false` saca los botones para mandar reportes y `mostrar` en `false` esconde los publicados. El mapa lo lee directo de la rama `main`, así que el cambio se ve en unos minutos. Si no lo puede leer, quedan apagados.

## Pedido de refuerzo

En las barreras bajas con altura medida, la ficha ofrece "Pedir que la refuercen". Primero pregunta si la barrera sigue baja, porque pudo haber obras después de la medición, y con el sí arma en el celular una imagen con el plano, el corte del terreno, lo que faltaría para los 12 m oficiales y los recursos mínimos. La persona la comparte por su cuenta: la página no envía ni guarda nada. La imagen dice que la obra la debe hacer únicamente la autoridad oficial.

Los puntos y sus medidas están en `REFUERZOS`, en la página; las cantidades salen de `cuentaRefuerzo` (volumen mínimo, camiones de 6 m³, 60 bolsones por día y por máquina) y son una estimación sin revisar por un técnico. No se ofrece en puentes, cortes ni terrenos bajos, donde levantar la barrera no alcanza, ni en la explanada del puerto de cargas, que el mapa toma cerrada. Si el río ya llegó a la altura de la barrera, en lugar de la imagen muestra el 103. Se prende con `"refuerzo": true` en `interruptor_reportes.json`; si falta o no se puede leer, el botón no aparece.

## Correrlo con Python

El terreno ya corregido, las defensas y los barrios vienen en `datos/`, así que el cálculo se puede repetir sin descargar nada más:

```
git clone https://github.com/santidkk-adkx/mapa-rio-formosa
cd mapa-rio-formosa
pip install -r requirements.txt
python 03_modelo_hidraulico_barrios.py   # por dónde y con qué altura entra el río (Linux ~5 min; Windows ~12 min)
python 04_exportar_paquete_web.py        # arma los datos de la página
```

Los resultados quedan en `datos/` (`metricas_barrios_escenarios.json`, `entradas_de_agua.json`, `ranking_barrios_inundacion.csv`) y el mapa se abre desde `web/mapa_inundacion_formosa.html`. Sin los archivos de OpenStreetMap, el paso 04 deja las calles que ya estaban en el paquete. Para probar otros supuestos: las alturas de las defensas están en `datos/auditoria_defensas_ciudad.json`, y el error del terreno y el cero del puerto, al principio de `03_modelo_hidraulico_barrios.py`.

## Cómo se genera todo, desde el principio

```
pip install -r requirements.txt
python 01_preparar_datos_y_barrios.py --build-barrios   # barrios
python 02_auditoria_defensas_ciudad.py --download       # láser ICESat-2 de la ciudad y alrededores (NASA, sin clave)
python 01b_terreno_con_laser.py                         # terreno corregido con el láser
python 02_auditoria_defensas_ciudad.py --analyze        # alturas de las defensas
python 02b_avenidas_elevadas.py                         # avenidas más altas que sus colectoras, puentes y viaductos
python 03_modelo_hidraulico_barrios.py                  # por dónde y con qué altura entra el río (Linux ~5 min; Windows ~12 min)
python 04_exportar_paquete_web.py                       # web/datos_mapa_ciudad.js y web/datos_escenario_*.js
```

Salvo el terreno ya corregido y su error (`datos/utm_terreno_laser.tif` y `datos/utm_error_terreno.tif`), los insumos pesados (terreno original, imágenes, ICESat-2, planos) no están en el repositorio: van en `datos/`. Las calles y el láser se descargan solos. Hay que conseguir aparte FABDEM v1-2 y Copernicus GLO-30, llevados a alturas SRVN16, y el Plano N° 5 de la Ordenanza 6959; el paso 1 los copia de la carpeta indicada en la variable `ORIGEN_ESTUDIO_PREVIO`.

La página baja al abrir solo el escenario actual (`datos_mapa_ciudad.js`, unos 1,3 MB comprimido); los otros tres se bajan al elegirlos. Si cambian los datos, hay que cambiar el `?v=` con que la página los pide, para que nadie vea una versión vieja guardada.

## Aviso, fuentes y derechos

El aviso completo, el método, los límites y las fuentes están en la misma página: `web/mapa_inundacion_formosa.html#metodo`.

- **Código:** MIT (ver [LICENSE](LICENSE)).
- **Terreno y mapas de agua** (`web/datos_*.js`, `datos/utm_terreno_laser.tif` y las demás alturas de `datos/`): derivan de FABDEM v1-2, licencia [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/deed.es), **sin uso comercial**. La licencia MIT no los cubre.
- **Calles y barrios:** © colaboradores de [OpenStreetMap](https://www.openstreetmap.org/copyright), licencia ODbL.
- **Barrios populares** (`datos/renabap_formosa.geojson`): [Registro Nacional de Barrios Populares](https://www.argentina.gob.ar/obras-publicas/sisu/renabap/mapa) (ReNaBaP), licencia [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.es).

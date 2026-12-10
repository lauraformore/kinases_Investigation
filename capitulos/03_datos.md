# Datos

## Fuente

Los datos de actividad vienen de **ChEMBL** {cite}`zdrazil2024chembl`, base de datos de bioactividad curada manualmente a partir de literatura primaria por el EMBL-EBI. Es la fuente estándar para QSAR y es de acceso libre.

```{admonition} Versión usada en este trabajo
:class: note
**ChEMBL_38**, publicada el 23 de noviembre de 2026. Descarga del 9 de diciembre de
2026: 26 582 registros de IC50 frente a `CHEMBL203` (EGFR humano), 14 767 moléculas
únicas, procedentes de 2 425 ensayos y 1 298 publicaciones.

La procedencia completa queda en `datos/crudos/chembl203_ic50_raw.json` y la descarga
se reproduce con `python scripts/descargar_chembl.py`. El CSV crudo (17 MB) no se
versiona; el JSON de procedencia sí, que es lo que hace citable el conjunto.
```

Alternativas y complementos:

- **BindingDB** — afinidades de unión, solapamiento parcial con ChEMBL.
- **PKIS / PKIS2** (GSK) — paneles de quinasas medidos en condiciones homogéneas; mucho menos ruido entre ensayos.
- **Davis et al. (2011)** y **Metz et al. (2011)** — matrices compuesto × quinasa, útiles para modelos multi-diana.
- **DrugBank / FDA** — anotación de fármacos aprobados, para contextualizar.

## Acceso

La descarga se hace contra la API REST de ChEMBL con `requests`, paginando de mil
en mil registros. Existe un cliente oficial (`chembl_webresource_client`) que
envuelve esta misma API, pero aquí se prefiere la llamada directa por dos razones:
una dependencia menos, y control explícito sobre la paginación y los reintentos,
que es justo lo que hace falta cuando el servidor falla a mitad de descarga.

```python
import requests

BASE = "https://www.ebi.ac.uk/chembl/api/data/activity.json"

params = {
    "target_chembl_id": "CHEMBL203",
    "standard_type": "IC50",
    "limit": 1000,      # máximo que acepta la API
    "offset": 0,
}
datos = requests.get(BASE, params=params, timeout=60).json()
total = datos["page_meta"]["total_count"]

filas = []
while True:
    filas.extend(datos["activities"])
    siguiente = datos["page_meta"].get("next")   # ruta relativa, no URL completa
    if not siguiente:
        break
    datos = requests.get("https://www.ebi.ac.uk" + siguiente, timeout=60).json()
```

El script real (`scripts/descargar_chembl.py`) añade reintentos con espera
creciente y, sobre todo, una **lista de servidores con conmutación automática**:

```python
HOSTS = ["https://www.ebi.ac.uk", "https://wwwdev.ebi.ac.uk"]
```

```{admonition} Por qué hace falta el segundo servidor
:class: warning
Durante la descarga de este proyecto (9 de diciembre de 2026) el servidor de
producción del EBI devolvía **HTTP 500 en todos sus endpoints**. El espejo de
desarrollo `wwwdev.ebi.ac.uk` servía los mismos datos de ChEMBL_38 con
normalidad. Un script que apunte a un solo host convierte una caída transitoria
de un servicio público en un proyecto parado.

Que el servidor usado quede anotado en el JSON de procedencia no es un detalle:
si los dos espejos sirvieran versiones distintas, esa línea sería la única
manera de saber de dónde salió cada número.
```

El resultado se guarda crudo en `datos/crudos/` y **no se modifica nunca**. Toda transformación produce ficheros nuevos en `datos/procesados/`.

## Curación

El filtrado es la parte del proyecto que más determina la calidad del modelo. Pasos, en orden:

### 1. Filtrado de registros

| Criterio | Acción | Motivo |
|---|---|---|
| `standard_units != 'nM'` | descartar | unidades no comparables |
| `standard_relation != '='` | descartar | `>` o `<` son censurados; se pierden pero no se pueden usar en regresión directa |
| `data_validity_comment` no nulo | descartar | ChEMBL marca valores sospechosos |
| `assay_type != 'B'` | descartar | se quieren ensayos bioquímicos, no celulares ni funcionales |
| `standard_value` nulo o ≤ 0 | descartar | imposible tomar logaritmo |
| `pchembl_value` fuera de [3, 12] | revisar | valores extremos suelen ser errores de transcripción |

### 2. Normalización de estructuras

Con RDKit:

- Parsear SMILES; descartar los que no parsean.
- **Desalar**: quedarse con el fragmento mayor (`SaltRemover` o selección del fragmento con más átomos pesados).
- **Neutralizar** cargas formales donde sea posible.
- **Estandarizar** tautómeros y grupos funcionales (`rdMolStandardize`).
- Generar **SMILES canónico** para detectar duplicados.
- Descartar moléculas con elementos fuera de `{C,N,O,S,P,F,Cl,Br,I,H}` (compuestos organometálicos no se modelan bien con fingerprints estándar).
- Descartar fuera del rango de peso molecular 150–900 Da.

### 3. Agregación de duplicados

Un mismo compuesto aparece a menudo medido varias veces. Regla:

- Convertir cada medida a pIC50.
- Agrupar por SMILES canónico.
- Si el rango intra-compuesto es **≤ 1 unidad log**, tomar la **mediana**.
- Si el rango es **> 1 unidad log**, descartar el compuesto: las medidas son incompatibles y no se sabe cuál creer.

```{note}
Conviene registrar cuántos compuestos se descartan por esta regla. Si es un
porcentaje alto, indica que se están mezclando ensayos muy distintos y habría
que restringir por `assay_chembl_id`.
```

### 4. Conversión a pIC50

$$\text{pIC50} = 9 - \log_{10}(\text{IC50 en nM})$$

(equivalente a $-\log_{10}$ de la concentración en molar)

## Tabla final

El dataset de modelado tiene una fila por compuesto:

| Columna | Tipo | Descripción |
|---|---|---|
| `chembl_id` | str | identificador del compuesto |
| `smiles` | str | SMILES canónico, estandarizado |
| `pic50` | float | variable objetivo |
| `n_medidas` | int | cuántas medidas se agregaron |
| `rango_log` | float | dispersión intra-compuesto |
| `scaffold` | str | esqueleto de Bemis–Murcko, para la partición |
| `mw`, `logp`, `tpsa`, `hbd`, `hba`, `rotb` | float | descriptores fisicoquímicos básicos |

Se guarda en `datos/procesados/dataset_modelado.parquet`.

## Trazabilidad

Cada paso del pipeline deja constancia del número de filas antes y después. Al final del capítulo se incluye una tabla de atrición:

Esta es la tabla real de este proyecto, generada por `scripts/limpiar_datos.py` y
guardada en `datos/procesados/trazabilidad.csv`:

| Paso | Registros | Moléculas |
|---|---:|---:|
| 0. Crudo de ChEMBL | 26 582 | 14 767 |
| 1. Solo bioquímico (celulares apartados) | 19 000 | 11 182 |
| 2. `assay_type = B` | 18 433 | 11 096 |
| 3. Relación `=` (fuera `>`, `<`, `>=`) | 14 081 | 8 511 |
| 4. Unidades en nM | 14 032 | 8 470 |
| 5. Sin `data_validity_comment` | 13 872 | 8 393 |
| 6. IC50 en rango plausible | 13 871 | 8 392 |
| 7. pIC50 recalculado y en rango | 13 871 | 8 392 |
| 8. Con SMILES | 13 862 | 8 383 |
| 9. Estructura estandarizada | 13 862 | 8 383 |
| 10. Solo elementos orgánicos comunes | 13 862 | 8 383 |
| 11. Peso molecular 150–900 Da | 13 580 | 8 300 |
| 12. Sin duplicados conflictivos | 9 949 | 7 442 |
| 13. Una fila por molécula | **7 429** | **7 429** |

```{admonition} Dónde se pierde de verdad el material
:class: important

Dos pasos explican casi toda la atrición, y conviene entenderlos porque no son
intercambiables:

**Separar los ensayos celulares (−7 582 registros, el 28 % del crudo).** Un IC50
medido en célula viva no es comparable con uno medido sobre la proteína
purificada: la molécula tiene que atravesar la membrana, puede ser expulsada por
bombas de eflujo, y compite con concentraciones de ATP mucho más altas. El valor
celular sale sistemáticamente peor y el desplazamiento no es constante. Estos
registros no se tiran: quedan reservados en
`datos/procesados/celulares.parquet` para un futuro modelo multitarea.

**Descartar los valores censurados (−4 352 registros).** Un `IC50 > 10000 nM`
no es un número, es una frontera: significa que a la máxima concentración
ensayada el compuesto no llegó a inhibir la mitad. Tratarlo como si fuera 10 000
introduciría un valor falso. Lo correcto con datos censurados sería un modelo de
supervivencia o una verosimilitud censurada; aquí se descartan, con el coste de
perder información sobre el extremo inactivo (ver el sesgo de publicación en el
cap. 9).

El filtro de duplicados elimina además **852 moléculas** cuyas medidas discrepaban
en más de 1 unidad log entre laboratorios. De las que sobreviven, la discrepancia
mediana es de 0.238 unidades: esa cifra se analiza en el capítulo 4.
```

```{admonition} Problema abierto: este filtro expulsa a los compuestos mejor estudiados
:class: warning

El criterio mide la discrepancia como **rango**, es decir, máximo menos mínimo. El
rango **crece con el número de medidas**: con dos valores rara vez supera 1 unidad
log, con doscientos la supera casi siempre, aunque la mayoría estén de acuerdo y
solo haya un par de valores extremos.

La consecuencia se puede comprobar en los datos crudos. Los inhibidores de EGFR
aprobados por la FDA son los compuestos más medidos de ChEMBL, y **ninguno
sobrevive a este filtro**:

| Fármaco | Medidas útiles | Rango pIC50 | |
|---|---:|---|---|
| Gefitinib | 224 | 4.64 – 10.00 | descartado |
| Osimertinib | 220 | 4.77 – 10.70 | descartado |
| Erlotinib | 179 | 4.04 – 10.54 | descartado |
| Afatinib | 105 | 5.85 – 10.21 | descartado |
| Lapatinib | 74 | 4.10 – 10.22 | descartado |

Entre las 7 429 moléculas que quedan, el máximo de `n_medidas` es **8**. Todo lo
medido más veces desapareció.

**Qué consecuencias tiene, en orden de gravedad:**

1. El techo de ruido del capítulo 4 (0.238) está **sesgado a la baja**: se calcula
   sobre los supervivientes, que lo son precisamente por tener poca dispersión.
2. El conjunto excluye por construcción los compuestos de referencia de la diana,
   que son los que un químico esperaría ver.
3. La validación externa con fármacos de la FDA (cap. 7) es externa por accidente:
   esos fármacos no faltan por ser química nueva, sino porque este filtro los sacó.

**Qué habría que hacer.** Sustituir el rango por una dispersión que no dependa del
número de medidas —desviación típica, rango intercuartílico o desviación absoluta
mediana— y fijar el umbral sobre ella. Es un cambio de una línea en
`scripts/limpiar_datos.py`, pero obliga a rehacer el pipeline entero y todas las
cifras de este libro, así que queda registrado como **P4** en `PENDIENTES.md` a la
espera de decisión.

El filtro **no está mal por descartar datos contradictorios**: un compuesto cuyas
medidas van de 4.0 a 10.5 es genuinamente problemático, y promediarlo produciría un
valor que no significa nada. Lo que está mal es el estadístico elegido, que
confunde «medidas contradictorias» con «medido muchas veces».
```

Sin esta tabla no es posible auditar el estudio ni reproducirlo.

## Reproducibilidad

- La versión de ChEMBL se fija y se anota (los datos cambian entre releases).
- Los ficheros crudos se versionan por fecha de descarga.
- Las semillas aleatorias se fijan en todas las particiones y modelos.
- Las dependencias se congelan en `environment.yml` (conda, recomendado) o
  `requirements.txt` (pip). Las versiones de `xgboost` y `scikit-learn` están
  **fijadas**, no acotadas: el modelo serializado en `modelos/modelo_final.joblib`
  produce predicciones distintas con otras versiones de XGBoost.

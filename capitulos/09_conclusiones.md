# Conclusiones

Este capítulo cierra el trabajo con las cifras que realmente se obtuvieron.
Todas las métricas provienen del test externo, sobre la partición cuya huella
SHA-256 está anotada en `datos/procesados/split.json`.

```{admonition} Las cifras de este capítulo se regeneraron el 10/12/2026
:class: important
Una versión anterior de este capítulo publicaba RMSE 0.809, R² 0.586 y
Spearman 0.775. Esas cifras eran correctas para la partición que las produjo,
pero esa partición **no se podía volver a generar**: `hacer_split.py` ordenaba
los scaffolds con `value_counts()`, que no define el orden entre empates, y 2 718
de los 2 743 scaffolds están empatados. Al reejecutar con otra versión de pandas
salía una partición distinta —solo 371 de las 1 139 moléculas de test
coincidían— y con ella otras métricas.

El arreglo (desempate por nombre de scaffold) está descrito al final del
capítulo. Las cifras de abajo son las de la partición ya estable y reproducible.
```

## Qué se construyó

Un modelo QSAR de regresión que predice la potencia de inhibición (pIC50) de
moléculas pequeñas frente a **EGFR humano (CHEMBL203)**, entrenado con **6 290**
compuestos curados de **ChEMBL_38** (publicada el 23 de noviembre de 2026).

| Elemento | Decisión tomada |
|---|---|
| Diana | EGFR humano, `CHEMBL203` |
| Variable objetivo | pIC50, recalculado como $9 - \log_{10}(\text{IC}_{50}\,[\text{nM}])$ |
| Registros crudos | 26 582 actividades IC50, 14 767 moléculas |
| Compuestos tras curación | **7 429** (6 290 desarrollo + 1 139 test externo) |
| Representación | Morgan ECFP4 (2 008 bits útiles) + 160 descriptores RDKit |
| Modelo final | XGBoost (`max_depth=7, lr=0.03, n=900, subsample=0.8, colsample=0.2, min_child_weight=1`) |
| Partición | Scaffold split de Bemis–Murcko: test externo 15 % + `GroupKFold(5)` sobre desarrollo |

La cascada completa de curación, con el recuento tras cada filtro, está en
`datos/procesados/trazabilidad.csv`. Los dos filtros que más recortan son la
separación de ensayos celulares (26 582 → 19 000) y el descarte de valores
censurados del tipo `IC50 > 10000 nM` (18 433 → 14 081).

## Resultados

| Métrica (test externo, scaffold split) | Valor | IC 95 % | Umbral fijado en cap. 2 | |
|---|---|---|---|---|
| RMSE | **0.776** | [0.708, 0.852] | < 0.8 | cumple en el valor, no en el intervalo |
| $R^2$ | **0.619** | [0.515, 0.692] | > 0.5 | cumple |
| Spearman ρ | **0.782** | [0.714, 0.827] | > 0.7 | cumple |
| MAE | 0.583 | — | — | |

Los tres umbrales se cumplen en el valor puntual. Pero el intervalo de confianza
del RMSE llega hasta 0.852, **por encima del umbral de 0.8**, así que la
afirmación «este modelo tiene un RMSE menor que 0.8» no se sostiene con los datos
disponibles. Lo que sí se sostiene es que está en el entorno de 0.78 ± 0.07.

```{admonition} De dónde sale el intervalo, y por qué no es el habitual
:class: note
Es un *bootstrap* de 2 000 remuestreos **por scaffold**, no por molécula. Dentro
de una familia química las moléculas son casi gemelas y sus errores están
correlacionados; remuestrear moléculas sueltas trataría las 1 139 como si fueran
independientes y daría un intervalo artificialmente estrecho. Remuestreando las
436 familias, el intervalo mide lo que de verdad importa: **cuánto dependen estas
cifras de qué familias cayeron en el test**.

Esa anchura —0.14 unidades de RMSE— es del mismo orden que las diferencias entre
modelos que se discuten más abajo. Conviene tenerlo presente antes de declarar
ganadores.
```

```{note}
Un RMSE de 0.78 equivale a equivocarse por un factor de **6.0×** en la
concentración. Para determinar la dosis de un compuesto eso sería inaceptable;
para **ordenar** qué compuestos sintetizar primero, que es el uso declarado, basta
con que el orden sea correcto — y Spearman 0.782 dice que lo es.
```

### Comparación con partición aleatoria

Esta es la cifra que más vale la pena publicar, porque casi nunca se reporta:

| Modelo | RMSE scaffold | RMSE aleatorio | Diferencia en $R^2$ |
|---|---|---|---|
| Ridge | 0.982 | 0.839 | +0.151 |
| Random Forest | 0.895 | 0.755 | +0.134 |
| HistGradientBoosting | 0.892 | 0.738 | +0.146 |
| XGBoost | 0.854 | 0.711 | +0.131 |
| LightGBM | 0.863 | 0.719 | +0.133 |

**El split aleatorio infla el $R^2$ en 0.14 de media.** Es el fenómeno que
documenta Sheridan {cite}`sheridan2013timesplit` y que las buenas prácticas de
QSAR {cite}`tropsha2010bestpractices` llevan años pidiendo que se reporte. Un trabajo que reportara
$R^2 = 0.71$ con partición aleatoria estaría describiendo un modelo cuyo
rendimiento real sobre esqueletos nuevos es 0.58. La brecha es sistemática y
aparece en los cinco modelos con señal, así que no es un artefacto de ninguno.
El baseline, que no aprende nada, es el único donde la brecha desaparece
(+0.004): justamente la comprobación de que la brecha mide memorización de
análogos y no otra cosa.

## Qué se aprendió

**Sobre el techo del problema.** El ruido experimental de los propios datos se
midió directamente: 1 765 compuestos tienen medida repetida y el desacuerdo
mediano entre laboratorios es de **0.24 unidades log**, lo que sitúa el RMSE
irreducible en torno a 0.25. El modelo está a unas 3.1 veces de ese suelo. La
distancia restante no se cierra con más ajuste de hiperparámetros: una búsqueda
aleatoria de 28 configuraciones solo ganó 0.005 de RMSE sobre una configuración
elegida a ojo (0.854 → 0.849), diferencia ocho veces menor que la dispersión
entre folds (±0.039).

**Sobre la representación.** Los descriptores fisicoquímicos resultaron mucho más
densos en información de lo esperado: 160 descriptores concentran el **44.4 %**
del impacto SHAP frente al 55.6 % repartido entre 2 008 bits de fingerprint. Por
feature, un descriptor pesa diez veces más que un bit (0.0070 frente a 0.0007).
No son relleno.

**Sobre el modelo.** El boosting sí se pagó, pero modestamente: XGBoost mejora a
Random Forest en 0.04 de RMSE y a Ridge en 0.13. Más revelador es que el
**ensamble no aportó nada**: combinar los cuatro modelos con pesos óptimos sobre
las predicciones *out-of-fold* dio 0.8496, frente a 0.8488 del XGBoost ajustado
solo. Los pesos lo explican — XGBoost 0.60, LightGBM 0.36, Ridge 0.04 y
**Random Forest exactamente 0.00**: el optimizador decide que Random Forest no
aporta nada que los otros no tengan ya. Los modelos de árboles cometen los mismos
errores en las mismas moléculas.

Y conviene mirar la escala: esas diferencias (0.001 entre ensamble y modelo
único, 0.005 por el ajuste de hiperparámetros) viven dentro de un intervalo de
confianza de 0.14. **Ninguna de las dos es distinguible de cero.** Se elige
XGBoost ajustado solo no porque gane, sino porque empata siendo más simple y
más interpretable.

**Sobre la química.** Aquí hay que ser más cauto de lo que invita el resultado.
Los fragmentos que el modelo asocia a **más** potencia incluyen varios enlaces
nitrogenados de tipo anilina: `CNc`, `ccc(cc)NC` y `cc(N)cc(c)Cl` —este último,
el motivo cloroanilina de gefitinib—. Eso sí encaja con el farmacóforo
4-anilinoquinazolina que la química medicinal de EGFR usa desde los años 90.

Pero los bits heteroaromáticos `cc(N)ncn` y `cc(c)ncn`, que son el patrón
nitrógeno–carbono–nitrógeno de pirimidinas y quinazolinas, salen con impacto
medio **negativo o prácticamente nulo**. Y el bit con más impacto absoluto de
todos (`bit_1152`) corresponde a un simple átomo de nitrógeno presente en el
92.8 % de las moléculas: una variable casi constante, que el modelo usa más como
ajuste de nivel que como señal química.

La lectura honesta es intermedia: **el modelo pondera positivamente parte del
farmacóforo conocido, pero no lo reconstruye entero**, y la atribución por bits
es demasiado ruidosa para afirmar más. Sobre la misma partición anterior la
conclusión parecía mucho más rotunda; que cambie al cambiar la partición es
precisamente el motivo para no apoyarse en ella.

## Limitaciones

1. **Dominio de aplicabilidad estrecho y cuantificado.** El error depende
   fuertemente de la distancia al entrenamiento:

   | Tanimoto al vecino más cercano | n | RMSE |
   |---|---|---|
   | < 0.30 | 16 | 1.567 |
   | 0.30 – 0.40 | 22 | 1.122 |
   | 0.40 – 0.50 | 63 | 0.926 |
   | 0.50 – 0.60 | 92 | 0.970 |
   | > 0.60 | 946 | 0.711 |

   El contraste entre los extremos es grande y robusto: las 16 moléculas más
   alejadas tienen **más del doble de RMSE** que las 946 cercanas. En cambio las
   bandas intermedias **no están ordenadas** —0.926 en la banda 0.40–0.50 contra
   0.970 en la 0.50–0.60— y con 63 y 92 moléculas ese desorden es ruido, no
   señal. La conclusión operativa aguanta: por debajo de Tanimoto 0.5 el error
   crece claramente y la predicción no debería usarse para decidir una síntesis.
   Lo que **no** se sostiene es leer la tabla como una escala fina de fiabilidad.

2. **Regresión a la media, medida por tramos.** El modelo comprime el rango:

   | pIC50 real | n | sesgo medio |
   |---|---|---|
   | < 5 | 73 | +0.967 |
   | 5 – 6 | 131 | +0.680 |
   | 6 – 7 | 221 | +0.263 |
   | 7 – 8 | 335 | −0.235 |
   | 8 – 9 | 347 | −0.501 |
   | > 9 | 32 | −1.034 |

   Infla las moléculas débiles y recorta las muy potentes en más de una unidad
   de media. Las más potentes son justamente las de interés, así que el valor
   absoluto predicho de un compuesto puntero no es de fiar — aunque su posición
   en el ranking sí.

3. **Una sola diana.** No dice nada sobre selectividad ni sobre el perfil del
   compuesto frente al resto del quinoma.

4. **Ruido de ensayo irreducible, y probablemente subestimado.** Los datos mezclan
   laboratorios, condiciones y concentraciones de ATP. Se descartaron 852 moléculas
   cuyas medidas discrepaban en más de 1 unidad log; del resto, 0.24 unidades de
   desacuerdo mediano son ruido que ningún modelo puede atravesar.

   Esa cifra de 0.24 es un **suelo optimista**. El filtro de duplicados mide la
   discrepancia como rango (máximo menos mínimo), que crece con el número de
   medidas, así que elimina sistemáticamente los compuestos más estudiados: entre
   los supervivientes el máximo de medidas por molécula es **8**, y los cinco
   inhibidores de EGFR aprobados por la FDA —con entre 74 y 224 medidas cada uno—
   quedaron todos fuera. El ruido real del dominio es mayor que el que se mide
   sobre los supervivientes. Registrado como **P4** en `PENDIENTES.md`; ver también
   el capítulo 3.

   Esto cambia además la lectura de la validación externa del capítulo 7: los siete
   fármacos aprobados no son moléculas que el modelo no haya visto por ser química
   nueva, sino moléculas que este filtro expulsó del conjunto.

5. **Sesgo de publicación.** ChEMBL sobre-representa compuestos activos: la
   mediana de pIC50 del conjunto es 7.20 y solo el 5.7 % cae por debajo de 5. El
   espacio de inactivos está mal cubierto, lo que contribuye al sesgo positivo en
   el tramo bajo.

6. **Solo estructura 2D.** No hay conformación, ni información del sitio de unión,
   ni dinámica.

7. **Colisión de hash en los fingerprints.** Un mismo bit de Morgan puede
   corresponder a varios entornos químicos distintos. La tabla
   `fragmentos_top.csv` da un ejemplo representativo por bit, no su definición
   completa, y no debe leerse como «este fragmento vale +0.13».

## Lo que el modelo no hace

```{warning}
Este modelo predice una propiedad de **moléculas**, no de **personas**. No es, ni
puede convertirse en, una herramienta de diagnóstico, cribado o pronóstico de
cáncer. No hay pacientes en los datos de entrenamiento, así que no hay nada que
pueda haber aprendido sobre pacientes. Cualquier uso clínico requeriría un
planteamiento distinto, datos distintos y validación regulatoria.
```

Dónde sí encaja: en la fase temprana de descubrimiento de fármacos, para
**priorizar qué compuestos sintetizar y ensayar** antes de gastar tiempo de
laboratorio. Con Spearman 0.782 sobre esqueletos nunca vistos, el modelo ordena
bien, que es lo que esa tarea necesita — con la salvedad de la validación con
fármacos aprobados que se discute más abajo.

## Cómo usar el modelo

El modelo existe para priorizar síntesis, así que el proyecto incluye la forma de
usarlo sin tener que reconstruir el pipeline:

```powershell
python scripts/predecir.py "CCOc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC"
python scripts/predecir.py --fichero candidatos.smi --salida predicciones.csv
```

Cada predicción llega con la similitud de Tanimoto al conjunto de entrenamiento y
la banda de fiabilidad correspondiente, tomada del dominio de aplicabilidad medido
en el capítulo 7. Una predicción fuera de dominio y una buena se parecen demasiado
si solo se mira el número.

```{admonition} Tres reglas para interpretar una predicción
:class: important

1. **Ordena mejor de lo que acierta.** Spearman 0.782 frente a RMSE 0.776. Sirve
   para decidir cuál de veinte candidatos sintetizar primero, no para estimar la
   potencia de uno solo.
2. **Subestima los compuestos muy potentes.** En el tramo pIC50 > 9 el sesgo medio
   es de −1.03 unidades. Una predicción de 8.3 puede corresponder a un 9.3 real; es
   un error sistemático, no aleatorio, y afecta justo al extremo de interés. La
   validación con fármacos de la FDA lo confirma en el peor sitio posible: los
   siete inhibidores aprobados quedan comprimidos entre 7.6 y 8.5 cuando sus pKi
   tabulados van de 7.99 a 9.50.
3. **Por debajo de Tanimoto 0.5, no decidir con esto.** El RMSE pasa de 0.71 a
   más de 1.1 — un factor de 13 en concentración.
```

Comprobación rápida de cordura, con los dos compuestos más potentes del test
externo y dos moléculas que no pintan nada aquí:

| Molécula | pIC50 real | predicho | Tanimoto | veredicto |
|---|---|---|---|---|
| `CHEMBL4787951` | 10.00 | 9.32 | 0.87 | fiable |
| `CHEMBL6120309` | 10.05 | **7.36** | 0.81 | fiable |
| cafeína | — | 5.38 | 0.26 | no usar |
| aspirina | — | 4.98 | 0.36 | poco fiable |

Las dos últimas son la respuesta correcta: no son inhibidores de quinasa, el
modelo no tiene nada parecido con qué compararlas y lo dice. La primera también
es correcta, achatada en el extremo como anticipa la regresión a la media.

**La segunda es el aviso que de verdad importa.** `CHEMBL6120309` tiene similitud
0.81 con el entrenamiento —dentro del dominio, marcada como fiable— y aun así el
modelo falla por 2.7 unidades log, un factor de 500 en concentración. El dominio
de aplicabilidad acota el error *en promedio*; no garantiza ninguna predicción
individual. Un compuesto puede parecerse mucho a lo conocido y ser una de esas
moléculas donde un cambio pequeño cambia la potencia por completo —lo que la
química medicinal llama un *activity cliff*—, y el fingerprint no distingue ese
caso de un análogo inocuo.

## Trabajo futuro

Por orden de coste/beneficio, y con lo aprendido aquí. Para calibrar expectativas
sobre lo que la IA puede y no puede aportar en descubrimiento de fármacos, la
revisión de Bender y Cortés-Ciriano {cite}`bender2021illusions` es buena lectura.


1. **Ampliar la validación externa con fármacos aprobados.** Ya hecha, pero con
   n = 7 y resultado no concluyente (ver el capítulo 7). Faltan los SMILES de
   mobcertinib y sunvozertinib, que ChEMBL no devuelve por nombre; añadirlos a
   mano en `quinasas/smiles_fda.csv` sube la muestra a 9. Aun así 9 fármacos no
   dan potencia estadística: la vía seria es validar contra un panel publicado
   con muchos más compuestos medidos en condiciones homogéneas, como PKIS2.
2. **Modelo multitarea con los datos celulares.** Ya reservados: 7 582 registros
   en `datos/procesados/celulares.parquet` (`PENDIENTES.md`, P1). Aporta señal al
   tronco compartido y acerca la predicción a lo que de verdad importa.
3. **Modelos de incertidumbre** — *conformal prediction* o ensambles profundos,
   para acompañar cada predicción de un intervalo. Dado lo bien que el dominio de
   aplicabilidad predice el error, aquí hay ganancia casi segura.
4. **Ampliar a varias dianas** y derivar un índice de selectividad.
5. **Clasificación activo/inactivo** con umbral justificado, para cribado virtual
   de librerías grandes (ZINC, Enamine REAL).
6. **Incorporar estructura 3D** — docking o descriptores del complejo. EGFR tiene
   abundantes cristales en el PDB.
7. **Validación prospectiva** — predecir compuestos de publicaciones posteriores a
   ChEMBL_38. Es la prueba más honesta que existe.

```{important}
Lo que **no** se recomienda como siguiente paso es seguir ajustando
hiperparámetros ni probar arquitecturas más complejas sobre los mismos datos. La
evidencia de este trabajo es que el techo no está en el algoritmo: 28
configuraciones de XGBoost ganaron 0.007 de RMSE, y el ensamble de cuatro modelos
ganó 0.001. La mejora tiene que venir de más datos, mejor representación o una
formulación distinta del problema.
```

## Reproducibilidad

- **Código y notebooks:** este repositorio. `python scripts/reconstruir.py`
  recorre la cadena completa en orden y se detiene en el primer paso que falle,
  en vez de continuar con ficheros de una ejecución anterior.
- **Versión de ChEMBL:** ChEMBL_38, publicada el 2026-11-23. Descarga del
  2026-12-09; procedencia completa en `datos/crudos/chembl203_ic50_raw.json`.
- **Dependencias:** `requirements.txt`.
- **Semillas:** `RANDOM_STATE = 42` en todos los scripts y notebooks.
- **Partición congelada y verificable:** `datos/procesados/split.parquet`, con su
  huella SHA-256 en `split.json`
  (`986ded18724cc9be…`). Verificada contra fugas: ningún scaffold aparece en dos
  particiones ni en dos folds.

```{admonition} La lección de reproducibilidad de este proyecto
:class: important

Durante semanas la partición **no era reproducible y nada lo delataba**.
`hacer_split.py` ordenaba los scaffolds con `value_counts()`, que ordena por
recuento pero no define el orden entre empates; 2 718 de los 2 743 scaffolds
están empatados con algún otro, así que de hecho el orden lo decidía la tabla
hash interna de pandas. Con otra versión de la librería salía otra partición.

Lo peligroso no fue el fallo, sino que **era invisible**. Los recuentos salían
idénticos —1 139 moléculas de test, 436 scaffolds, 1 258 por fold— porque las
cuotas los fijan. Solo cambiaban *qué* moléculas. Comprobar tamaños, que es lo
que uno comprueba, no detectaba nada.

Tres cosas se hacen ahora de otra manera, y las tres son generalizables:

1. **Desempatar siempre explícitamente.** Si un orden influye en el resultado, no
   puede depender de un detalle de implementación. `recuento_estable()` desempata
   por nombre.
2. **Huella de la partición.** `split.json` guarda un SHA-256 de las asignaciones.
   Unas métricas solo significan algo junto a la partición que las produjo.
3. **Anotar las versiones que produjeron los números**, no solo las que se
   requieren. `split.json` registra pandas y numpy; `modelo_final.json`, los
   hiperparámetros y la fecha.

Dicho de otro modo: fijar la semilla **no** basta para que un experimento sea
reproducible. `random_state=42` estaba ahí desde el principio.
```
- **Decisiones registradas:** `Objetivo.txt` (alcance y estado) y `PENDIENTES.md`
  (decisiones resueltas y tareas abiertas).
- **Para reconstruir el libro:** `jupyter-book build .`

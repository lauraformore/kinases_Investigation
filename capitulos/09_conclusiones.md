# Conclusiones

Este capítulo cierra el trabajo con las cifras que realmente se obtuvieron.
Todas las métricas provienen del test externo, abierto una sola vez el 9 de
diciembre de 2026.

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
| Modelo final | XGBoost (`max_depth=8, lr=0.05, n=600, colsample=0.5, min_child_weight=3`) |
| Partición | Scaffold split de Bemis–Murcko: test externo 15 % + `GroupKFold(5)` sobre desarrollo |

La cascada completa de curación, con el recuento tras cada filtro, está en
`datos/procesados/trazabilidad.csv`. Los dos filtros que más recortan son la
separación de ensayos celulares (26 582 → 19 000) y el descarte de valores
censurados del tipo `IC50 > 10000 nM` (18 433 → 14 081).

## Resultados

| Métrica (test externo, scaffold split) | Valor | Umbral fijado en cap. 2 | |
|---|---|---|---|
| RMSE | **0.809** | < 0.8 | marginalmente por encima |
| $R^2$ | **0.586** | > 0.5 | cumple |
| Spearman ρ | **0.775** | > 0.7 | cumple |
| MAE | 0.607 | — | |

Dos de los tres umbrales se cumplen. El RMSE se queda en 0.809 frente a un
objetivo de 0.8: una diferencia de 0.009, muy por debajo de la variabilidad entre
folds (±0.032). Decir que «se cumplió» sería maquillar; decir que «se falló»
sería exagerar. Lo honesto es que el modelo aterrizó justo en el umbral.

```{note}
Un RMSE de 0.81 equivale a equivocarse por un factor de **6.4×** en la
concentración. Para determinar la dosis de un compuesto eso sería inaceptable;
para **ordenar** qué compuestos sintetizar primero, que es el uso declarado, basta
con que el orden sea correcto — y Spearman 0.775 dice que lo es.
```

### Comparación con partición aleatoria

Esta es la cifra que más vale la pena publicar, porque casi nunca se reporta:

| Modelo | RMSE scaffold | RMSE aleatorio | Diferencia en $R^2$ |
|---|---|---|---|
| Ridge | 0.970 | 0.820 | +0.161 |
| Random Forest | 0.894 | 0.744 | +0.146 |
| XGBoost | 0.845 | 0.697 | +0.135 |
| LightGBM | 0.867 | 0.705 | +0.151 |

**El split aleatorio infla el $R^2$ en 0.14 de media.** Un trabajo que reportara
$R^2 = 0.72$ con partición aleatoria estaría describiendo un modelo cuyo
rendimiento real sobre esqueletos nuevos es 0.59. La brecha es sistemática y
aparece en los cuatro modelos, así que no es un artefacto de ninguno.

## Qué se aprendió

**Sobre el techo del problema.** El ruido experimental de los propios datos se
midió directamente: 1 765 compuestos tienen medida repetida y el desacuerdo
mediano entre laboratorios es de **0.24 unidades log**, lo que sitúa el RMSE
irreducible en torno a 0.25. El modelo está a unas 3.2 veces de ese suelo. La
distancia restante no se cierra con más ajuste de hiperparámetros: una búsqueda
aleatoria de 28 configuraciones solo ganó 0.007 de RMSE sobre una configuración
elegida a ojo.

**Sobre la representación.** Los descriptores fisicoquímicos resultaron mucho más
densos en información de lo esperado: 160 descriptores concentran el **42.8 %**
del impacto SHAP frente al 57.2 % repartido entre 2 008 bits de fingerprint. Por
feature, un descriptor pesa diez veces más que un bit. No son relleno.

**Sobre el modelo.** El boosting sí se pagó, pero modestamente: XGBoost mejora a
Random Forest en 0.05 de RMSE y a Ridge en 0.13. Más revelador es que el
**ensamble no aportó nada**: promediar los cuatro modelos con pesos óptimos dio
0.8376 frente a 0.8388 de XGBoost solo. Los pesos ajustados lo explican — XGBoost
se lleva 0.81 y Random Forest 0.00. Los modelos de árboles cometen los mismos
errores en las mismas moléculas, así que promediarlos no añade información.

**Sobre la química.** Los fragmentos con más peso SHAP son los motivos `cnc` y
`ncn`, el patrón nitrógeno–carbono–nitrógeno característico de pirimidinas y
quinazolinas, junto al enlace anilino `[C@H]Nc`. Ese es exactamente el grupo que
establece los puentes de hidrógeno con la región bisagra del sitio de ATP de
EGFR. **El modelo reconstruyó por su cuenta el farmacóforo que la química
medicinal usa desde hace tres décadas**, sin que esa información estuviera
codificada en ninguna parte. Es el indicio más fuerte de que la señal aprendida
es química real y no un artefacto del conjunto de datos.

## Limitaciones

1. **Dominio de aplicabilidad estrecho y cuantificado.** El error depende
   fuertemente de la distancia al entrenamiento:

   | Tanimoto al vecino más cercano | n | RMSE |
   |---|---|---|
   | < 0.30 | 18 | 1.268 |
   | 0.30 – 0.40 | 39 | 1.183 |
   | 0.40 – 0.50 | 45 | 1.157 |
   | 0.50 – 0.60 | 84 | 0.962 |
   | > 0.60 | 953 | 0.742 |

   Por debajo de Tanimoto 0.5 el error prácticamente se duplica. Toda predicción
   debería acompañarse de esta similitud, y por debajo de 0.5 no debería usarse
   para decidir una síntesis.

2. **Regresión a la media, medida por tramos.** El modelo comprime el rango:

   | pIC50 real | n | sesgo medio |
   |---|---|---|
   | < 5 | 47 | +1.139 |
   | 5 – 6 | 174 | +0.727 |
   | 6 – 7 | 257 | +0.265 |
   | 7 – 8 | 297 | −0.169 |
   | 8 – 9 | 316 | −0.439 |
   | > 9 | 48 | −0.803 |

   Infla las moléculas débiles y recorta las muy potentes en 0.8 unidades de
   media. Las más potentes son justamente las de interés, así que el valor
   absoluto predicho de un compuesto puntero no es de fiar — aunque su posición
   en el ranking sí.

3. **Una sola diana.** No dice nada sobre selectividad ni sobre el perfil del
   compuesto frente al resto del quinoma.

4. **Ruido de ensayo irreducible.** Los datos mezclan laboratorios, condiciones y
   concentraciones de ATP. Se descartaron 852 moléculas cuyas medidas discrepaban
   en más de 1 unidad log; del resto, 0.24 unidades de desacuerdo mediano son
   ruido que ningún modelo puede atravesar.

5. **Sesgo de publicación.** ChEMBL sobre-representa compuestos activos: la
   mediana de pIC50 del conjunto es 7.20 y solo el 6 % cae por debajo de 5. El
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
laboratorio. Con Spearman 0.775 sobre esqueletos nunca vistos, el modelo ordena
bien, que es lo que esa tarea necesita.

## Trabajo futuro

Por orden de coste/beneficio, y con lo aprendido aquí:

1. **Validación externa con inhibidores aprobados por la FDA.** Pendiente
   (`PENDIENTES.md`, P2). Gefitinib, erlotinib y lapatinib pertenecen a la familia
   4-anilinoquinazolina, que quedó en desarrollo; predecirlos es la prueba de
   cordura más directa y es gratis.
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

- **Código y notebooks:** este repositorio. Los scripts de `scripts/` reproducen
  la cadena completa en orden: `descargar_chembl.py` → `limpiar_datos.py` →
  `hacer_split.py` → `representar.py` → `modelar.py` → `buscar_hp.py` →
  `evaluar.py` → `interpretar.py`.
- **Versión de ChEMBL:** ChEMBL_38, publicada el 2026-11-23. Descarga del
  2026-12-09; procedencia completa en `datos/crudos/chembl203_ic50_raw.json`.
- **Dependencias:** `requirements.txt`.
- **Semillas:** `RANDOM_STATE = 42` en todos los scripts y notebooks.
- **Partición congelada:** `datos/procesados/split.parquet`. Verificada contra
  fugas: ningún scaffold aparece en dos particiones ni en dos folds.
- **Decisiones registradas:** `Objetivo.txt` (alcance y estado) y `PENDIENTES.md`
  (decisiones resueltas y tareas abiertas).
- **Para reconstruir el libro:** `jupyter-book build .`

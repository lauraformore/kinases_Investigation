# Tareas pendientes

## P1 — Modelo multi-task con datos celulares  *(decidido 2026-12-09)*

**Estado:** datos ya reservados, sin empezar.

**Archivo:** `datos/procesados/celulares.parquet` — 7 582 registros apartados
durante la limpieza del capítulo 03.

**Por qué están aparte.** Un IC50 medido en célula viva no es comparable con uno
medido sobre la proteína purificada: la molécula primero tiene que atravesar la
membrana, puede ser expulsada por bombas de eflujo, y dentro de la célula compite
con concentraciones de ATP mucho más altas. El valor celular sale sistemáticamente
peor (más alto) y el desplazamiento no es constante. Apilarlos en la misma columna
`y` metería varianza que no viene de la química de la molécula.

**Qué hacer cuando se retome.**

1. Aplicar a `celulares.parquet` la misma cascada de limpieza del capítulo 03
   (relación `=`, unidades nM, sin `data_validity_comment`, estandarización RDKit,
   mediana de duplicados). El script `scripts/limpiar_datos.py` ya tiene las
   funciones; hay que parametrizarlo para que acepte el archivo de entrada.
2. Construir el dataset largo: una fila por par (molécula, tipo de ensayo), con
   columna `tarea ∈ {bioquimico, celular}`.
3. Entrenar multi-task: un tronco compartido (fingerprint + descriptores) y una
   cabeza de regresión por tarea. Alternativas razonables:
   - MLP con dos cabezas de salida y máscara de pérdida para valores ausentes.
   - LightGBM/XGBoost por tarea, con la predicción bioquímica como variable de
     entrada de la celular (stacking).
4. **El split por scaffold debe ser compartido entre ambas tareas.** Si una
   molécula cae en entrenamiento para la tarea bioquímica y en prueba para la
   celular, hay fuga de información.
5. Métrica de interés adicional: el *desplazamiento* bioquímico → celular, que es
   una señal indirecta de permeabilidad celular.

**Beneficio esperado:** las moléculas con medida celular pero sin medida
bioquímica aportan señal al tronco compartido, y la tarea celular está más cerca
de lo que de verdad importa en descubrimiento de fármacos.

---

## P2 — Validación externa con inhibidores aprobados por la FDA

**Estado:** script listo (`scripts/validacion_fda.py`), falta ejecutarlo con red.

**La tabla ya estaba en el repo:**
`quinasas/FDA-approved-small-molecule-PKIs_12-05-25(PKI properties-2025).csv`
— 101 inhibidores de quinasa aprobados, compilados por Robert Roskoski Jr.
(Blue Ridge Institute for Medical Research), actualizada a diciembre de 2025.
Separador `;`, decimal con coma, y una fila de cortesía antes de la cabecera real.

**De los 101, nueve tienen EGFR entre sus dianas primarias:**
Afatinib (9.33), Erlotinib (9.50), Gefitinib (9.30), Lapatinib (9.00),
Dacomitinib (8.70), Sunvozertinib (8.89), Osimertinib (8.15), Lazertinib (7.99),
Mobcertinib (7.22). El número entre paréntesis es el pKi tabulado.

```{warning}
**Trampa del filtrado: `VEGFR` contiene `EGFR` como subcadena.** Un filtro
ingenuo por `contains("EGFR")` cuela diez inhibidores de VEGFR —axitinib,
pazopanib, sorafenib, sunitinib, vandetanib y compañía— que son de otra quinasa
y arruinarían la validación. El script usa `(?<!V)EGFR` para excluirlos.
```

**Dos avisos metodológicos:**

1. **La tabla trae pKi, no pIC50.** Son escalas distintas (cap. 02). Por eso la
   métrica principal es la **correlación de rangos de Spearman**: se comprueba si
   el modelo *ordena* bien los fármacos, no si acierta el valor absoluto. Un RMSE
   entre pIC50 predicho y pKi tabulado no sería interpretable.
2. **Varios de estos fármacos están en ChEMBL** y por tanto pueden haber caído en
   el conjunto de entrenamiento. El script marca cada uno como `EN ENTRENAMIENTO`
   / `en test externo` / `nunca vista`, y calcula la correlación por separado para
   las no vistas. Sin esa distinción la validación no sería externa.

**Cómo ejecutarlo** (necesita red, que el entorno de Claude no tiene):

```
python scripts/validacion_fda.py
```

Pide los SMILES a ChEMBL por nombre y los cachea en `quinasas/smiles_fda.csv`.
Si algún fármaco no aparece —los más recientes como sunvozertinib o zongertinib
pueden faltar—, basta añadir su SMILES a mano en ese CSV y volver a ejecutar.

---

## Resuelto — Ajuste de hiperparámetros y ensamble (2026-12-09)

**Búsqueda aleatoria:** 28 configuraciones de XGBoost, cribadas con 3 folds y la
finalista confirmada con los 5 (`scripts/buscar_hp.py` → `busqueda_hp.csv`).

| | RMSE scaffold CV |
|---|---|
| XGBoost a ojo | 0.8457 |
| **XGBoost ajustado** (cfg 3) | **0.8388** |
| Ensamble ponderado (ridge+rf+xgb+lgbm) | 0.8376 |

**Decisión: se usa XGBoost ajustado solo, no el ensamble.** La ganancia del
ensamble es de 0.001 RMSE, muy por debajo del ruido entre folds (±0.032), y a
cambio complica la interpretabilidad del capítulo 08: SHAP sobre un ensamble de
cuatro modelos no da una atribución limpia por fragmento molecular.

Los pesos óptimos lo confirman: XGBoost se lleva 0.81, Random Forest 0.00. Los
modelos de árboles están demasiado correlacionados entre sí para que promediarlos
aporte algo. Solo Ridge (0.12) suma un poco de señal distinta, y no basta.

**Hiperparámetros finales:** `max_depth=8, learning_rate=0.05, n_estimators=600,
subsample=1.0, colsample_bytree=0.5, min_child_weight=3, reg_lambda=2.0`.

---

## Resuelto — Evaluación sobre el test externo (2026-12-09)

**El test externo quedó consumido.** 1 139 moléculas, 436 scaffolds nunca vistos.

| Métrica | Valor |
|---|---|
| RMSE | **0.809** |
| MAE | 0.607 |
| R² | 0.586 |
| Spearman | 0.775 |

Salió **mejor** que la validación cruzada (0.839), lo cual es esperable: el modelo
final se entrenó con los 6 290 compuestos de desarrollo, mientras que en cada fold
de la CV solo veía 5 032. Más datos, menos error.

### Dominio de aplicabilidad — funciona

| Tanimoto al vecino más cercano | n | RMSE |
|---|---|---|
| < 0.30 (lejos) | 18 | 1.268 |
| 0.30 – 0.40 | 39 | 1.183 |
| 0.40 – 0.50 | 45 | 1.157 |
| 0.50 – 0.60 | 84 | 0.962 |
| > 0.60 (cerca) | 953 | **0.742** |

El error crece de forma monótona al alejarse del entrenamiento. Esto permite
acompañar cada predicción de una advertencia honesta: **por debajo de Tanimoto 0.5
el error se duplica** y la predicción no debería usarse para priorizar síntesis.

### Regresión a la media — confirmada y cuantificada

| pIC50 real | n | sesgo medio |
|---|---|---|
| < 5 | 47 | **+1.139** (sobreestima) |
| 5 – 6 | 174 | +0.727 |
| 6 – 7 | 257 | +0.265 |
| 7 – 8 | 297 | −0.169 |
| 8 – 9 | 316 | −0.439 |
| > 9 | 48 | **−0.803** (subestima) |

El modelo aplana los extremos: infla las moléculas débiles y recorta las muy
potentes. **Las más potentes son justo las interesantes**, y ahí pierde 0.8
unidades en promedio. Para cribado virtual esto importa menos (el orden se
conserva: Spearman 0.775), pero el valor absoluto predicho de un compuesto muy
potente no es de fiar.

### Peores predicciones

De los 10 mayores errores, 3 tienen similitud < 0.40 — fuera de dominio, error
esperado. Los otros 7 están dentro de dominio y merecen revisión manual: suelen
delatar datos mal copiados en ChEMBL más que fallos del modelo.

---

## Resuelto — Interpretabilidad (2026-12-09)

**Nota técnica:** `shap` 0.49 no lee el formato de modelo de XGBoost 3.x
(`base_score` serializado como lista). Se usa el cálculo SHAP nativo de XGBoost
(`booster.predict(..., pred_contribs=True)`), que da valores exactos para árboles
y no depende de la librería `shap` para el cálculo. Valor base = 7.078, que es
justo la media de pIC50 del conjunto de desarrollo.

### Reparto del impacto

| Tipo | % del impacto total | nº features |
|---|---|---|
| Fingerprints (fragmentos) | 57.2 % | 2 008 |
| Descriptores fisicoquímicos | 42.8 % | 160 |

Los descriptores pesan desproporcionadamente: 160 features se llevan el 43 % del
impacto, mientras 2 008 bits se reparten el 57 %. Impacto medio por feature:
0.0067 por descriptor contra 0.0007 por bit — diez veces más.

### Fragmentos que el modelo considera relevantes

| Fragmento | Dirección | Presente en |
|---|---|---|
| `cnc` | sube potencia | 85.8 % |
| `cc(c)ncn` / `cc(N)ncn` | mixto | ~30 % |
| `[C@H]Nc` | sube potencia | 24.1 % |
| `ccc(Nc)c(c)O` | baja potencia | 47.2 % |

**Validación química:** los motivos `ncn` y `cnc` son el patrón nitrógeno-carbono-
nitrógeno de pirimidinas y quinazolinas, que es exactamente el grupo que forma los
puentes de hidrógeno con la región bisagra (*hinge*) del sitio de ATP de EGFR. El
fragmento `[C@H]Nc` corresponde al enlace anilino. Es decir: **el modelo aprendió
por su cuenta el farmacóforo que la química medicinal conoce desde los años 90**,
sin que nadie se lo dijera.

Esto es la mejor señal de que no está explotando un artefacto de los datos.

### Limitación

Los bits de Morgan son difíciles de leer uno a uno: un mismo bit puede
corresponder a varios entornos químicos distintos (colisión de hash). La tabla
`fragmentos_top.csv` muestra **un** ejemplo representativo por bit, no la
definición completa del bit.

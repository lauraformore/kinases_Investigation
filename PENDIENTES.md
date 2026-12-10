# Tareas pendientes

> **Este fichero no repite cifras.** Antes contenía copias de los resultados del
> libro, y al regenerar la partición quedaron desfasadas sin que nada avisara. Los
> números viven en los capítulos, que los calculan al compilar. Aquí solo queda lo
> que está por hacer y por qué.

## P1 — Modelo multi-task con datos celulares  *(decidido 2026-12-09)*

**Estado:** datos ya reservados, sin empezar.

**Archivo:** `datos/procesados/celulares.parquet` — los registros de ensayo celular
apartados durante la limpieza del capítulo 3.

**Por qué están aparte.** Un IC50 medido en célula viva no es comparable con uno
medido sobre la proteína purificada: la molécula primero tiene que atravesar la
membrana, puede ser expulsada por bombas de eflujo, y dentro de la célula compite
con concentraciones de ATP mucho más altas. El valor celular sale sistemáticamente
peor (más alto) y el desplazamiento no es constante. Apilarlos en la misma columna
`y` metería varianza que no viene de la química de la molécula.

**Qué hacer cuando se retome.**

1. Aplicar a `celulares.parquet` la misma cascada de limpieza del capítulo 3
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

## P2 — Validación externa con inhibidores de la FDA  *(hecha, resultado no concluyente)*

**Estado:** ejecutada el 2026-12-10. Está en el **capítulo 7**; aquí solo lo que
queda por hacer.

Salió **negativa**: con los siete fármacos aprobados de EGFR que no estaban en el
entrenamiento, la correlación de rangos no es distinguible de cero.

```{note}
**Por qué no estaban en el entrenamiento.** No por ser química nueva: los siete
están en los datos crudos de ChEMBL, y es el filtro de duplicados el que los
expulsó (ver **P4**). La validación es externa de hecho, pero por un motivo
distinto del que se supondría, y conviene decirlo al reportarla.
``` Lo que sí se ve
con claridad es que el modelo comprime el rango y subestima a los siete, que es la
regresión a la media documentada en el mismo capítulo.

**Lo que falta:**

1. **Los SMILES de mobcertinib y sunvozertinib.** ChEMBL no los devuelve por
   nombre. Añadirlos a mano en `quinasas/smiles_fda.csv` (columnas `Drug,smiles`)
   y volver a ejecutar `python scripts/validacion_fda.py` sube la muestra a nueve.
2. **Una validación con potencia estadística de verdad.** Nueve fármacos siguen
   siendo pocos. La vía seria es un panel publicado con decenas o cientos de
   compuestos medidos en condiciones homogéneas: **PKIS2** (GSK) es el candidato
   natural, y además evita el problema de mezclar pKi con pIC50.

---

## P4 — El filtro de duplicados expulsa a los compuestos mejor estudiados  *(abierta, decisión pendiente)*

**Estado:** diagnosticado el 2026-12-10, sin corregir. Documentado en los capítulos
3, 4 y 9.

### El problema

`scripts/limpiar_datos.py` descarta una molécula si sus medidas discrepan en más de
1 unidad log, y mide esa discrepancia como **rango** (máximo menos mínimo):

```python
rango = g.max() - g.min()
conflictivos = set(rango[rango > 1.0].index)
```

El rango crece con el número de medidas. Con dos valores rara vez pasa de 1 unidad;
con doscientos la pasa casi siempre, aunque la mayoría coincidan y solo haya un par
de valores extremos. **El criterio no distingue «medidas contradictorias» de
«compuesto muy medido».**

### La evidencia

Los cinco inhibidores de EGFR aprobados por la FDA están en los datos crudos y
ninguno sobrevive:

| Fármaco | ChEMBL ID | Medidas útiles | Rango pIC50 |
|---|---|---:|---|
| Gefitinib | CHEMBL939 | 224 | 4.64 – 10.00 |
| Osimertinib | CHEMBL3353410 | 220 | 4.77 – 10.70 |
| Erlotinib | CHEMBL553 | 179 | 4.04 – 10.54 |
| Afatinib | CHEMBL1173655 | 105 | 5.85 – 10.21 |
| Lapatinib | CHEMBL554 | 74 | 4.10 – 10.22 |

Entre las 7 429 moléculas del dataset final, el máximo de `n_medidas` es **8**.

Reproducir el diagnóstico: estandarizar los SMILES del crudo con el mismo
procedimiento del capítulo 3, comparar el primer bloque del InChIKey contra el de
cada fármaco, y mirar el rango de pIC50 de sus medidas tras los filtros tabulares.

### Qué está en juego

1. El techo de ruido de 0.238 del capítulo 4 está **sesgado a la baja**: se calcula
   sobre moléculas que sobrevivieron, en parte, por tener poca dispersión.
2. El dataset excluye por construcción los compuestos de referencia de la diana.
3. La validación externa con fármacos de la FDA es externa por accidente.

### Las dos opciones

**A — Cambiar el criterio.** Sustituir el rango por una dispersión que no dependa
del número de medidas: desviación típica, rango intercuartílico o desviación
absoluta mediana. Es un cambio pequeño en el código.

*Coste:* obliga a rehacer el pipeline completo (`python scripts/reconstruir.py`) y
todas las cifras del libro cambian otra vez. *Beneficio:* recupera los compuestos
de referencia y da un techo de ruido honesto.

*Cuidado al implementarlo:* con una dispersión robusta, un compuesto con 200
medidas de las que 190 coinciden y 10 son disparatadas **sí** pasaría el filtro, y
su mediana sería un valor razonable. Eso es lo que se busca. Pero habría que
decidir qué hacer con los compuestos cuyas medidas son genuinamente bimodales
(típico cuando se mezclan ensayos con distinta concentración de ATP, o mutantes de
EGFR con el silvestre): la mediana ahí tampoco significa nada. Un criterio
razonable sería exigir, además, un mínimo de medidas para aplicar el estadístico
robusto, y conservar la regla del rango para los compuestos con dos o tres medidas.

**B — No tocarlo y documentarlo.** Es lo que está hecho ahora mismo. El libro
explica el sesgo en los capítulos 3, 4 y 9 y advierte de que el techo de ruido es
optimista.

*Coste:* el dataset sigue sin los compuestos de referencia, y un revisor puede
señalarlo. *Beneficio:* nada que rehacer, y las cifras publicadas siguen siendo
válidas para el dataset tal como está definido.

### Recomendación

**A**, antes de que el libro se cite o se use como base de otro trabajo. Un dataset
de inhibidores de EGFR que no contiene gefitinib ni erlotinib es difícil de
defender, y el argumento de que «el filtro los quitó» describe el problema en lugar
de resolverlo. Pero es una decisión del proyecto, no técnica: si el objetivo es
cerrar el semillero con lo que hay, **B** es defendible siempre que la limitación
quede escrita, que ya lo está.

---

## P3 — Terminar las licencias  *(abierta, bloquea publicar el repo)*

`LICENCIA.md` recoge el análisis. Las decisiones que faltan:

1. Elegir licencia para el código y crear el archivo `LICENSE`. Sin él rige «todos
   los derechos reservados» y nadie puede reutilizar el trabajo legalmente.
2. Declarar la licencia del texto del libro.
3. Revisar las condiciones de uso de la tabla de Roskoski (`quinasas/`) antes de
   publicar el repositorio: es una compilación con autoría, no un conjunto de datos
   libre.

Los datos derivados de ChEMBL heredan **CC BY-SA 3.0**; eso no es opcional y está
explicado en `LICENCIA.md`.

---

## Resueltas

Las decisiones ya cerradas están documentadas donde corresponde, con las cifras
que las sostienen:

| Tema | Dónde |
|---|---|
| Alcance del proyecto (diana, variable objetivo, validación) | `Objetivo.txt`, capítulo 2 |
| Curación de datos y tabla de atrición | capítulo 3 |
| Ajuste de hiperparámetros y por qué no se usa un ensamble | capítulo 6 |
| Evaluación sobre el test externo y dominio de aplicabilidad | capítulo 7 |
| Interpretabilidad (SHAP, bits a fragmentos) | capítulo 8 |
| Partición no reproducible: diagnóstico y arreglo | capítulo 9, «Reproducibilidad» |

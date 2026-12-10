# Licencias y procedencia del material

Este proyecto mezcla código propio con datos de terceros, y cada parte tiene sus
condiciones. Esto importa antes de publicar el libro o el repositorio.

```{warning}
**Hay una decisión pendiente aquí.** El código de este repositorio todavía no
tiene licencia asignada. Sin un archivo `LICENSE`, la ley por defecto es
«todos los derechos reservados»: nadie puede reutilizarlo legalmente, ni siquiera
citándolo. Si el proyecto va a ser público, hay que elegir.
```

## 1. Código (`scripts/`, celdas de los notebooks)

**Sin licencia asignada.** Opciones razonables para un proyecto académico:

| Licencia | Qué permite | Cuándo elegirla |
|---|---|---|
| **MIT** | Todo, incluido uso comercial, solo exige mantener el aviso | Máxima difusión; es la norma en software científico |
| **BSD-3** | Igual que MIT, más prohibición de usar el nombre para promocionar | Si preocupa el aval implícito |
| **GPL-3** | Obliga a que los derivados sean también libres | Si se quiere que las mejoras vuelvan |

Para un repositorio de investigación cuyo objetivo es que el método se pueda
auditar y reutilizar, **MIT** es la opción habitual y la menos friccionante.

## 2. Texto del libro (capítulos, figuras propias)

**Sin licencia asignada.** Lo convencional en una obra divulgativa o de tesis es
**CC BY 4.0** (atribución), que permite citar y reproducir indicando la fuente.

## 3. Datos de ChEMBL — **esto no es opcional**

Los datos de bioactividad descargados de ChEMBL se distribuyen bajo
**Creative Commons Attribution-ShareAlike 3.0 Unported (CC BY-SA 3.0)**.

Dos consecuencias prácticas:

1. **Atribución.** Hay que citar ChEMBL y la versión concreta. Este proyecto lo
   hace en el capítulo 3 y en `datos/crudos/chembl203_ic50_raw.json`
   (ChEMBL_38, publicada el 2026-11-23).
2. **Share-alike.** Un conjunto de datos *derivado* de ChEMBL —y
   `dataset_modelado.parquet` lo es— hereda la obligación de distribuirse bajo
   la misma licencia o una compatible. Esto afecta a los `.parquet` y `.csv` de
   `datos/procesados/`, no al código que los genera.

```{note}
**¿Y el modelo entrenado?** Si un modelo de ML entrenado sobre datos CC BY-SA
constituye una «obra derivada» es una cuestión jurídicamente no resuelta, y
varía según la jurisdicción. La postura prudente, y la que sigue este proyecto,
es citar la fuente de forma visible y no afirmar que el modelo está libre de
obligaciones. En la práctica aquí es poco relevante: `modelos/` no se versiona
y el modelo se reconstruye desde los scripts.
```

## 4. Tabla de inhibidores aprobados por la FDA

`quinasas/FDA-approved-small-molecule-PKIs_12-05-25(PKI properties-2025).csv`
procede de la recopilación de **Robert Roskoski Jr.** (Blue Ridge Institute for
Medical Research), que acompaña a sus revisiones anuales en *Pharmacological
Research*.

Es una compilación con autoría. Se usa aquí como conjunto de validación externa
y debe citarse como tal. **No debe redistribuirse como si fuera un conjunto de
datos propio ni sin atribución.** Si el repositorio se hace público, lo correcto
es o bien enlazar a la fuente original en lugar de incluir el archivo, o bien
comprobar las condiciones de uso que indica el autor.

## 5. Software utilizado

Todo el stack es software libre y se cita en la bibliografía: RDKit (BSD-3),
scikit-learn (BSD-3), XGBoost (Apache-2.0), LightGBM (MIT), SHAP (MIT),
pandas y NumPy (BSD-3), Jupyter Book (BSD-3).

## Qué hacer para cerrar esto

1. Elegir licencia de código y crear el archivo `LICENSE` en la raíz.
2. Declarar la licencia del texto (en `intro.md` o en el pie del libro).
3. Mantener `datos/procesados/` fuera del repositorio, o distribuirlo
   explícitamente bajo CC BY-SA 3.0. Hoy está en `.gitignore` salvo unos pocos
   CSV de resultados agregados, que son estadísticas y no el conjunto de datos.
4. Revisar las condiciones de la tabla de Roskoski antes de publicar el repo.

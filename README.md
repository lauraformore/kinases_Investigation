# Investigación de inhibidores de quinasas

Jupyter Book con una investigación computacional sobre inhibidores de quinasas: modelo
QSAR que predice la potencia de inhibición (**pIC50**) a partir de la estructura química.

## Contenido

```
intro.md                     portada y resumen del proyecto
capitulos/
  01_introduccion_quinasas   biología de quinasas y su papel en oncología
  02_planteamiento           qué se predice y qué no se puede concluir
  03_datos                   ChEMBL, curación y criterios de inclusión
  04_eda                     análisis exploratorio
  05_representacion_moleculas fingerprints y descriptores
  06_modelado_ml             baseline, Ridge, Random Forest, XGBoost, LightGBM
  07_evaluacion              scaffold split, métricas, dominio de aplicabilidad
  08_interpretabilidad       SHAP y mapeo de bits a fragmentos
  09_conclusiones            resultados, limitaciones, trabajo futuro
  10_glosario                términos de química y de ML usados en el libro
referencias.md / .bib        bibliografía
LICENCIA.md                  licencias del código, del texto y de los datos
datos/                       crudos y procesados (no se versionan)
modelos/                     modelos entrenados (no se versionan)
```

## Puesta en marcha

Con Anaconda (recomendado; RDKit se instala mejor desde conda-forge):

```powershell
conda env create -f environment.yml
conda activate kinases
python -m ipykernel install --user --name kinases --display-name "Python (kinases)"
```

Si conda se queja de los Términos de Servicio de los canales `defaults` de Anaconda,
aceptarlos (`conda tos accept ...`, el comando exacto aparece en el error) o quitar
`defaults` de la configuración (`conda config --remove channels defaults`); el ambiente
solo usa `conda-forge`. En los notebooks, elegir el kernel **Python (kinases)**.

Alternativa con pip: `pip install -r requirements.txt` (RDKit y shap pueden dar más
problemas en Windows).

## Compilar el libro

```powershell
jupyter-book build .
```

Abrir `_build/html/index.html`.

Los notebooks **sí se ejecutan** al compilar (`execute_notebooks: "cache"` en
`_config.yml`), así que el libro publicado lleva las tablas y figuras reales. Eso
exige haber reconstruido antes `datos/procesados/` y `modelos/` con los scripts
(ver más abajo); si faltan, la compilación falla en el capítulo 4.

La caché vive en `.jupyter_cache/`: un notebook solo se vuelve a ejecutar si cambia
su código. Para forzar la reejecución completa, borrar esa carpeta.

## Alcance

El modelo predice una propiedad de **moléculas** (su potencia frente a una quinasa en un
ensayo bioquímico), no una propiedad de pacientes. No es una herramienta de diagnóstico.
El capítulo 2 desarrolla esta distinción y el planteamiento que se sigue.

## Usar el modelo con moléculas nuevas

```powershell
conda activate kinases
python scripts/predecir.py "CCOc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC"
python scripts/predecir.py --fichero candidatos.smi --salida predicciones.csv
```

Devuelve el pIC50 predicho, el IC50 aproximado en nM, la similitud al conjunto de
entrenamiento y una banda de fiabilidad calibrada con el test externo.

## Reconstruir todo desde cero

Un solo comando recorre los once pasos en orden y **para en el primero que
falle**, en vez de seguir con ficheros de una ejecución anterior:

```powershell
conda activate kinases
python scripts/reconstruir.py --con-descarga --con-fda
```

Las dos opciones son para los pasos que necesitan internet (bajar ChEMBL y pedir
los SMILES de los fármacos de la FDA). Sin ellas se reconstruye todo lo demás a
partir de los datos crudos que ya estén en disco. Tarda aproximadamente una hora,
casi toda en la búsqueda de hiperparámetros.

Para repetir solo un tramo:

```powershell
python scripts/reconstruir.py --lista
python scripts/reconstruir.py --desde representar --hasta evaluar
```

> **Cuidado al ejecutar los scripts a mano.** El orden importa, y `modelar.py` y
> `buscar_hp.py` **acumulan** filas en `resultados_cv.csv` y `busqueda_hp.csv`. Si
> se cambia la partición sin borrar esos ficheros, quedan mezcladas filas de dos
> particiones distintas y nada avisa. `reconstruir.py` los borra en el paso que
> toca.

Luego:

```powershell
jupyter-book build .
```

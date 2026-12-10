# Glosario

Este proyecto cruza dos vocabularios que rara vez se encuentran: el de la química
medicinal y el del aprendizaje automático. Varios términos significan cosas
distintas en cada uno —«validación» y «actividad» son los peores—, así que aquí
van definidos como se usan en este libro.

## Química y farmacología

**Quinasa (proteína quinasa).** Enzima que transfiere un grupo fosfato desde el
ATP a otra proteína. El genoma humano codifica 518, y muchas controlan señales de
proliferación celular; por eso son dianas oncológicas de primera línea.

**EGFR.** *Epidermal Growth Factor Receptor*. La quinasa estudiada aquí; su
identificador en ChEMBL es `CHEMBL203`. No confundir con **VEGFR**, otra quinasa
cuyo nombre contiene «EGFR» como subcadena y que arruina los filtros ingenuos de
texto (ver capítulo 7).

**Sitio de ATP.** La cavidad de la quinasa donde encaja el ATP. La mayoría de los
inhibidores aprobados compiten por este hueco, de ahí que compartan rasgos
estructurales.

**Región bisagra (*hinge*).** El tramo de la quinasa que forma puentes de
hidrógeno con el adenina del ATP. Un inhibidor competitivo suele imitar esos
puentes; el patrón `ncn` de las quinazolinas que aparece en el capítulo 8 es
exactamente eso.

**IC50.** Concentración de compuesto que reduce a la mitad la actividad de la
enzima en un ensayo. Se mide en nM o µM. **Depende de las condiciones del
ensayo**, muy en particular de la concentración de ATP, porque el inhibidor y el
ATP compiten.

**pIC50.** $-\log_{10}$ del IC50 expresado en molar; equivalente a
$9 - \log_{10}(\text{IC50 en nM})$. Es la variable objetivo de este trabajo. Un
pIC50 de 9 es 1 nM (muy potente); uno de 5 es 10 µM (débil). Se trabaja en escala
logarítmica porque las concentraciones abarcan muchos órdenes de magnitud y
porque la energía de unión es logarítmica en la concentración.

**Ki / pKi.** Constante de inhibición y su logaritmo negativo. Mide afinidad e
intenta ser independiente de las condiciones del ensayo. **No es intercambiable
con el pIC50**: correlacionan, pero el desplazamiento entre ambos varía de ensayo
en ensayo. Por eso la validación externa del capítulo 7 compara *rangos* y no
valores absolutos.

**Ensayo bioquímico vs. celular.** El bioquímico mide sobre proteína purificada;
el celular, sobre células vivas. En el celular la molécula tiene que atravesar la
membrana, puede ser expulsada por bombas de eflujo y compite con mucho más ATP,
así que el valor sale sistemáticamente peor. En este proyecto solo se modela el
bioquímico (`assay_type = B`); los celulares quedan apartados.

**Valor censurado.** Una medida del tipo `IC50 > 10000 nM`. No es un número sino
una frontera: a la máxima concentración ensayada el compuesto no llegó a inhibir
la mitad. Tratarlo como si fuera 10 000 inventaría un dato.

**SMILES.** Cadena de texto que codifica la estructura 2D de una molécula.
`CC(=O)Oc1ccccc1C(=O)O` es la aspirina.

**InChIKey.** Identificador de longitud fija derivado de la estructura. Sirve para
detectar que dos SMILES distintos son la misma molécula.

**Estandarización.** Poner todas las estructuras en la misma convención antes de
compararlas: quitar contraiones (desalar), neutralizar cargas, fijar tautómeros.
Sin esto, la misma molécula aparece varias veces y contamina la partición.

**Scaffold de Bemis–Murcko.** El esqueleto de una molécula: se le quitan las
cadenas laterales y queda el sistema de anillos con sus conectores. Dos análogos
cercanos comparten scaffold. Es la unidad de agrupación de la partición.

**Farmacóforo.** El conjunto de rasgos estructurales responsables de la actividad.
En EGFR, el núcleo 4-anilinoquinazolina de gefitinib y erlotinib.

## Representación molecular

**Descriptor.** Un número calculado de la estructura: peso molecular, logP,
superficie polar, número de donantes de puente de hidrógeno. Aquí se usan 160.

**Fingerprint (huella molecular).** Vector de bits donde cada posición indica la
presencia de un entorno químico. Convierte una molécula en algo que un modelo
puede digerir.

**ECFP4 / Morgan radio 2.** El fingerprint usado aquí. Para cada átomo recoge su
entorno hasta dos enlaces de distancia, lo codifica y lo proyecta sobre 2 048
posiciones.

**Colisión de hash.** Como hay más entornos químicos posibles que posiciones,
entornos distintos acaban en el mismo bit. Por eso un bit no se puede leer como
«este fragmento concreto vale +0.13» (capítulo 8).

**Tanimoto.** Medida de similitud entre dos fingerprints: bits en común divididos
entre bits totales. Va de 0 a 1. Aquí se usa para medir cuán lejos está una
molécula nueva del conjunto de entrenamiento.

## Aprendizaje automático

**QSAR.** *Quantitative Structure–Activity Relationship*. La familia de métodos
que relaciona estructura química con actividad medida. Este proyecto es un QSAR.

**Regresión.** Predecir un número continuo (aquí, el pIC50), frente a
clasificación, que predice una categoría.

**Scaffold split.** Partir los datos de modo que todas las moléculas con el mismo
esqueleto caigan del mismo lado. Impide que el modelo se evalúe sobre análogos casi
idénticos a los que vio entrenando. **Es la decisión metodológica más importante
del proyecto**: con partición aleatoria el $R^2$ sale 0.14 más alto sin que el
modelo sea mejor.

**Fuga de información (*leakage*).** Que algo del conjunto de prueba influya en el
entrenamiento. En QSAR la forma más común es la partición aleatoria con análogos
repartidos entre train y test.

**Test externo.** Partición apartada al principio y abierta una sola vez, al
final. Si se mira varias veces para decidir, deja de ser externo.

**Validación cruzada (CV).** Partir el desarrollo en $k$ trozos y entrenar $k$
veces, dejando uno fuera cada vez. Aquí `GroupKFold(5)` agrupando por scaffold.

```{admonition} «Validación» significa dos cosas distintas
:class: warning
En machine learning, *validación* es la partición que se usa para ajustar
decisiones (hiperparámetros, elección de modelo). En farmacología, *validación*
es confirmar experimentalmente que algo funciona. Cuando el capítulo 7 habla de
«validación externa con fármacos de la FDA» está más cerca del segundo sentido:
comprobar que el modelo ordena bien moléculas reales.
```

**Out-of-fold (OOF).** Predicción de una molécula hecha por el modelo del fold en
que esa molécula quedaba fuera del entrenamiento. Permite probar ensambles sin
volver a entrenar.

**Hiperparámetro.** Ajuste que no se aprende de los datos sino que se fija antes
(profundidad del árbol, tasa de aprendizaje).

**Gradient boosting / XGBoost / LightGBM.** Modelos que suman árboles de decisión,
cada uno corrigiendo el error del anterior. XGBoost ajustado es el modelo final.

**RMSE.** Raíz del error cuadrático medio, en unidades de pIC50. Un RMSE de 0.8
significa equivocarse por un factor de ~6 en concentración.

**$R^2$.** Fracción de la varianza explicada. 0 es tan bueno como predecir siempre
la media; 1 es perfecto.

**Spearman ρ.** Correlación de *rangos*: mide si el modelo **ordena** bien, sin
exigir que acierte el valor. Para priorizar qué sintetizar primero, es la métrica
que importa.

**Dominio de aplicabilidad.** La región del espacio químico donde las predicciones
del modelo son fiables. Aquí se cuantifica con la similitud de Tanimoto al vecino
más cercano del entrenamiento.

**Regresión a la media.** La tendencia del modelo a aplanar los extremos:
sobreestima lo muy débil y subestima lo muy potente. En este proyecto está medida
por tramos en el capítulo 7.

**SHAP.** Método que reparte la predicción entre las variables de entrada,
indicando cuánto empuja cada una hacia arriba o hacia abajo. Da atribución local
(por molécula) que luego se agrega.

**Importancia por permutación.** Alternativa a SHAP: se baraja una variable y se
mide cuánto empeora el modelo. Más lenta, pero no depende de la estructura interna
del modelo.

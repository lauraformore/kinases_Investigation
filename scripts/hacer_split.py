# -*- coding: utf-8 -*-
"""
Particion del dataset por esqueleto de Murcko (scaffold split).

Estrategia (decidida 2026-12-09):
  1. TEST EXTERNO (~15%): scaffolds completos, apartados y nunca tocados
     hasta el capitulo 07. Se eligen de forma estratificada por tamano de
     familia para que el test contenga tanto scaffolds huerfanos como
     familias medianas.
  2. DESARROLLO (~85%): GroupKFold(5) por scaffold, con asignacion greedy
     balanceada por tamano. Cada scaffold va completo a un solo fold, y
     ningun fold se lleva una porcion desproporcionada.

El scaffold dominante (4-anilinoquinazolina, 452 compuestos) se fuerza a
DESARROLLO: es la familia de gefitinib/erlotinib/lapatinib y se evalua
aparte con la validacion externa FDA. Dentro de la CV rota igual que los
demas, asi que SI se mide como test en el fold que le toque.

Salida: datos/procesados/split.parquet
        columnas: inchikey, scaffold, particion ('dev'|'test'), fold (0-4 o -1)
"""

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

SEMILLA = 42
FRAC_TEST = 0.15
N_FOLDS = 5

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"

df = pd.read_parquet(PROC / "dataset_modelado.parquet")
print(f"dataset: {len(df)} moleculas, {df.scaffold.nunique()} scaffolds\n")


def recuento_estable(serie):
    """value_counts() con los empates desempatados por nombre.

    REPRODUCIBILIDAD: value_counts() solo garantiza el orden por recuento.
    Entre scaffolds con el mismo recuento el orden lo fija la tabla hash
    interna de pandas, que es un detalle de implementacion y cambia entre
    versiones. Aqui 2718 de 2743 scaffolds estan empatados con algun otro
    (1807 aparecen una sola vez), asi que ese orden decide de hecho que
    familias caen en el test externo: sin desempate explicito, la misma
    semilla da particiones distintas en pandas distintos, y con ellas
    metricas distintas.
    """
    tam = serie.value_counts()
    return tam.iloc[np.lexsort((tam.index.to_numpy(), -tam.to_numpy()))]


tam = recuento_estable(df.scaffold)
dominante = tam.index[0]
print(f"scaffold dominante (forzado a dev): {tam.iloc[0]} cmpds")
print(f"  {dominante}\n")


# ------------------------------------------------- 1. TEST EXTERNO
# Estratificar por tamano de familia para que el test no sea solo huerfanos.
def bucket(n):
    if n == 1:
        return "huerfano"
    if n <= 5:
        return "pequeno"
    if n <= 30:
        return "mediano"
    return "grande"


info = pd.DataFrame({"scaffold": tam.index, "n": tam.values})
info["bucket"] = info.n.map(bucket)
info = info[info.scaffold != dominante]          # el dominante no es candidato

objetivo = int(len(df) * FRAC_TEST)
test_scaffolds = []
# cuota de cada bucket proporcional a su peso en compuestos
peso = info.groupby("bucket").n.sum() / info.n.sum()

for b, grupo in info.groupby("bucket"):
    cuota = objetivo * peso[b]
    cands = grupo.sample(frac=1.0, random_state=SEMILLA)
    acum = 0
    for s, n in zip(cands.scaffold, cands.n):
        if acum >= cuota:
            break
        test_scaffolds.append(s)
        acum += n

test_scaffolds = set(test_scaffolds)
es_test = df.scaffold.isin(test_scaffolds)
print(f"TEST EXTERNO : {es_test.sum()} cmpds ({es_test.mean():.1%}), "
      f"{len(test_scaffolds)} scaffolds")
print(f"DESARROLLO   : {(~es_test).sum()} cmpds ({(~es_test).mean():.1%}), "
      f"{df[~es_test].scaffold.nunique()} scaffolds\n")


# ------------------------------- 2. GroupKFold greedy balanceado en desarrollo
dev = df[~es_test]
tam_dev = recuento_estable(dev.scaffold)        # desc, empates por nombre

carga = np.zeros(N_FOLDS, dtype=int)
asignacion = {}
for s, n in tam_dev.items():                    # mayor a menor
    f = int(np.argmin(carga))                   # al fold mas vacio
    asignacion[s] = f
    carga[f] += n

df["particion"] = np.where(es_test, "test", "dev")
df["fold"] = df.scaffold.map(asignacion).fillna(-1).astype(int)

print("Balance de folds en DESARROLLO:")
print(f"{'fold':>5} {'cmpds':>7} {'scaffolds':>10} {'pIC50 medio':>12} {'sd':>6}")
for f in range(N_FOLDS):
    sub = df[(df.particion == "dev") & (df.fold == f)]
    print(f"{f:>5} {len(sub):>7} {sub.scaffold.nunique():>10} "
          f"{sub.pic50.mean():>12.3f} {sub.pic50.std():>6.3f}")

fold_dominante = asignacion[dominante]
print(f"\nEl scaffold dominante quedo en el fold {fold_dominante}: "
      f"ahi actua como test y en los otros 4 como train.")

print("\nComprobacion de fuga: ningun scaffold en dos particiones/folds")
chk = df.groupby("scaffold").agg(p=("particion", "nunique"), f=("fold", "nunique"))
assert (chk.p == 1).all() and (chk.f == 1).all(), "FUGA DETECTADA"
print("  OK")

print(f"\npIC50 test  : media {df[df.particion=='test'].pic50.mean():.3f}")
print(f"pIC50 dev   : media {df[df.particion=='dev'].pic50.mean():.3f}")

salida = PROC / "split.parquet"
part = df[["inchikey", "molecule_chembl_id", "scaffold", "particion", "fold"]]
part.to_parquet(salida, index=False)
print(f"\nGuardado: {salida.name}")

# ------------------------------------------------------- huella de la particion
# Las metricas publicadas solo significan algo junto a la particion que las
# produjo. Sin esta huella no hay forma de saber si el split que tienes en disco
# es el mismo que generó los numeros del libro: los recuentos (1139 test, 436
# scaffolds, 1258 por fold) salen identicos aunque las moleculas sean otras, asi
# que comparar tamaños no sirve de nada.
clave = "\n".join(
    f"{i}\t{p}\t{f}" for i, p, f in
    sorted(zip(part.inchikey, part.particion, part.fold))
)
huella = hashlib.sha256(clave.encode()).hexdigest()

ficha = {
    "generado": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    "huella_sha256": huella,
    "semilla": SEMILLA,
    "n_moleculas": int(len(part)),
    "n_dev": int((part.particion == "dev").sum()),
    "n_test": int((part.particion == "test").sum()),
    "n_scaffolds_test": int(part[part.particion == "test"].scaffold.nunique()),
    "scaffold_dominante": dominante,
    "fold_del_dominante": int(fold_dominante),
    "versiones": {"pandas": pd.__version__, "numpy": np.__version__},
}
(PROC / "split.json").write_text(json.dumps(ficha, indent=2), encoding="utf-8")
print(f"Huella de la particion (sha256): {huella[:16]}...")
print(f"  anotada en split.json junto con la semilla y las versiones usadas.")

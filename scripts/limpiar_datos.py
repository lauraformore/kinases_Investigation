# -*- coding: utf-8 -*-
"""
Limpieza de datos crudos de ChEMBL -> dataset de modelado.

Entrada : datos/crudos/chembl203_ic50_raw.csv   (NUNCA se modifica)
Salidas : datos/procesados/dataset_modelado.parquet   <- target pIC50, solo bioquimico
          datos/procesados/celulares.parquet          <- reservado para multi-task
          datos/procesados/trazabilidad.csv           <- cuantas filas quedan en cada paso

Uso: python scripts/limpiar_datos.py
"""

import numpy as np
import pandas as pd
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

RAIZ = Path(__file__).resolve().parent.parent
CRUDO = RAIZ / "datos" / "crudos" / "chembl203_ic50_raw.csv"
PROC = RAIZ / "datos" / "procesados"
PROC.mkdir(parents=True, exist_ok=True)

FORMATOS_CELULARES = {
    "cell-based format", "cell membrane format", "organism-based format",
}
ELEMENTOS_OK = {"H", "B", "C", "N", "O", "F", "Si", "P", "S",
                "Se", "Cl", "Br", "I"}

traza = []


def paso(nombre, df):
    traza.append({"paso": nombre, "registros": len(df),
                  "moleculas": df["molecule_chembl_id"].nunique()})
    print(f"  {nombre:<46} {len(df):>7} reg  "
          f"{df['molecule_chembl_id'].nunique():>7} mol")
    return df


# ---------------------------------------------------------------- 0. carga
print("\n== Filtros tabulares ==")
df = pd.read_csv(CRUDO, low_memory=False)
paso("0. crudo ChEMBL", df)

# ------------------------------------------------- 1. separar ensayo celular
es_celular = (df["bao_label"].isin(FORMATOS_CELULARES)) | (df["assay_type"] == "F")
celulares = df[es_celular].copy()
df = df[~es_celular].copy()
paso("1. solo bioquimico (celulares apartados)", df)

# --------------------------------------------- 2. solo ensayo bioquimico 'B'
df = df[df["assay_type"] == "B"].copy()
paso("2. assay_type = B", df)

# --------------------------------------------------- 3. valores no censurados
df = df[df["standard_relation"] == "="].copy()
paso("3. relation = '='  (fuera >, <, >=)", df)

# ----------------------------------------------------------- 4. unidades nM
df = df[df["standard_units"] == "nM"].copy()
paso("4. unidades en nM", df)

# ------------------------------------------- 5. sin marcas de duda de ChEMBL
df = df[df["data_validity_comment"].isna()].copy()
paso("5. sin data_validity_comment", df)

# ----------------------------------------------------- 6. valores plausibles
df["standard_value"] = pd.to_numeric(df["standard_value"], errors="coerce")
df = df[df["standard_value"].between(0.01, 1e8, inclusive="both")].copy()
paso("6. IC50 en rango plausible", df)

# ------------------------------------------------- 7. pIC50 recalculado a mano
#    pIC50 = -log10(M) = -log10(nM * 1e-9) = 9 - log10(nM)
df["pIC50"] = 9.0 - np.log10(df["standard_value"])
df = df[df["pIC50"].between(2.0, 12.0)].copy()
paso("7. pIC50 recalculado y en rango", df)

# ------------------------------------------------------------ 8. SMILES util
df = df[df["canonical_smiles"].notna()].copy()
paso("8. con SMILES", df)


# ------------------------------------------------- 9. estandarizacion RDKit
print("\n== Estandarizacion RDKit ==")
_fragmento = rdMolStandardize.LargestFragmentChooser()
_neutral = rdMolStandardize.Uncharger()


def estandarizar(smiles):
    """Devuelve (smiles_limpio, inchikey, mol) o (None, None, None)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None, None
    try:
        mol = rdMolStandardize.Cleanup(mol)      # sanitiza, normaliza
        mol = _fragmento.choose(mol)             # quita sales / contraiones
        mol = _neutral.uncharge(mol)             # neutraliza cargas
        mol = rdMolStandardize.Cleanup(mol)
    except Exception:
        return None, None, None
    if mol is None or mol.GetNumAtoms() == 0:
        return None, None, None
    return Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol), mol


print(f"  estandarizando {len(df)} estructuras...")
res = [estandarizar(s) for s in df["canonical_smiles"]]
df["smiles_limpio"] = [r[0] for r in res]
df["inchikey"] = [r[1] for r in res]
mols = {i: r[2] for i, r in zip(df.index, res)}

df = df[df["smiles_limpio"].notna()].copy()
paso("9. estructura estandarizada", df)


# ------------------------------------------------- 10. elementos permitidos
def elementos_ok(idx):
    m = mols.get(idx)
    return m is not None and all(
        a.GetSymbol() in ELEMENTOS_OK for a in m.GetAtoms())


df = df[[elementos_ok(i) for i in df.index]].copy()
paso("10. solo elementos organicos comunes", df)

# ----------------------------------------------------------- 11. peso 150-900
df["MW"] = [Descriptors.MolWt(mols[i]) for i in df.index]
df = df[df["MW"].between(150, 900)].copy()
paso("11. peso molecular 150-900 Da", df)


# ------------------------------------------- 12. duplicados -> mediana / fuera
print("\n== Duplicados ==")
g = df.groupby("inchikey")["pIC50"]
rango = g.max() - g.min()
n_medidos = g.size()

conflictivos = set(rango[rango > 1.0].index)
print(f"  moleculas medidas mas de una vez : {(n_medidos > 1).sum()}")
print(f"  descartadas por discrepancia > 1 : {len(conflictivos)}")

df = df[~df["inchikey"].isin(conflictivos)].copy()
paso("12. sin duplicados conflictivos", df)

agg = (df.groupby("inchikey")
         .agg(molecule_chembl_id=("molecule_chembl_id", "first"),
              smiles=("smiles_limpio", "first"),
              pic50=("pIC50", "median"),
              n_medidas=("pIC50", "size"),
              rango_log=("pIC50", lambda s: float(s.max() - s.min())),
              mw=("MW", "first"))
         .reset_index())
print(f"  colapsado a una fila por molecula  : {len(agg)}")
traza.append({"paso": "13. una fila por molecula",
              "registros": len(agg), "moleculas": len(agg)})


# ------------------------------------- 14. descriptores y esqueleto de Murcko
print("\n== Descriptores y scaffolds ==")
filas = []
for smi in agg["smiles"]:
    m = Chem.MolFromSmiles(smi)
    try:
        esq = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception:
        esq = ""
    filas.append({
        "scaffold": esq if esq else "ACICLICO",
        "logp": Descriptors.MolLogP(m),
        "tpsa": Descriptors.TPSA(m),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(m),
        "anillos": rdMolDescriptors.CalcNumRings(m),
        "atomos_pesados": m.GetNumHeavyAtoms(),
        "fraccion_csp3": rdMolDescriptors.CalcFractionCSP3(m),
    })
agg = pd.concat([agg, pd.DataFrame(filas, index=agg.index)], axis=1)
print(f"  scaffolds unicos: {agg['scaffold'].nunique()}")


# ------------------------------------------------------------- 15. guardar
agg.to_parquet(PROC / "dataset_modelado.parquet", index=False)
# El CSV es una copia del parquet (1.8 MB) que NINGUN script lee: esta solo para
# poder abrir el dataset en Excel o mirarlo con `head`. Si molesta, se puede
# borrar esta linea sin romper nada del pipeline.
agg.to_csv(PROC / "dataset_modelado.csv", index=False)
celulares.to_parquet(PROC / "celulares.parquet", index=False)
pd.DataFrame(traza).to_csv(PROC / "trazabilidad.csv", index=False)

print("\n== Guardado ==")
print(f"  dataset_modelado.parquet : {len(agg)} moleculas, {len(agg.columns)} columnas")
print(f"  celulares.parquet        : {len(celulares)} registros (reservado multi-task)")
print(f"  trazabilidad.csv         : {len(traza)} pasos")
print("\n-- pIC50 final --")
print(agg["pic50"].describe().round(3).to_string())

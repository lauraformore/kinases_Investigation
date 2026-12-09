# -*- coding: utf-8 -*-
"""
Capitulo 05 - Representacion molecular.
SMILES -> fingerprints de Morgan (ECFP4) + descriptores fisicoquimicos RDKit.

Entrada : datos/procesados/dataset_modelado.parquet
          datos/procesados/split.parquet
Salidas : datos/procesados/X_fp.npy        matriz de bits (uint8)
          datos/procesados/X_desc.parquet  descriptores filtrados
          datos/procesados/meta.parquet    y + scaffold + particion + fold
          datos/procesados/bits_activos.npy  mascara de bits conservados
"""

import numpy as np
import pandas as pd
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

FP_SIZE = 2048
RADIUS = 2
MIN_FREQ = 5          # un bit debe aparecer en >= 5 moleculas
CORR_MAX = 0.95       # descriptores mas correlacionados que esto: se descarta uno

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"

df = pd.read_parquet(PROC / "dataset_modelado.parquet")
split = pd.read_parquet(PROC / "split.parquet")[["inchikey", "particion", "fold"]]
df = df.merge(split, on="inchikey", how="left")
assert df.particion.notna().all(), "hay moleculas sin particion"
print(f"moleculas: {len(df)}")

mols = [Chem.MolFromSmiles(s) for s in df.smiles]
assert all(m is not None for m in mols)

# ------------------------------------------------ fingerprints de Morgan
gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=FP_SIZE)
X_fp = np.zeros((len(mols), FP_SIZE), dtype=np.uint8)
for i, m in enumerate(mols):
    X_fp[i] = gen.GetFingerprintAsNumPy(m)

activos = X_fp.sum(axis=0)
print(f"\nFingerprints ECFP{2*RADIUS} ({FP_SIZE} bits)")
print(f"  bits siempre a 0      : {(activos == 0).sum()}")
print(f"  bits en < {MIN_FREQ} moleculas : {(activos < MIN_FREQ).sum()}")
mask = activos >= MIN_FREQ
X_fp = X_fp[:, mask]
print(f"  bits conservados      : {mask.sum()}")
print(f"  densidad media        : {X_fp.mean():.4f}")

# ------------------------------------------- descriptores fisicoquimicos
print("\nDescriptores RDKit")
desc = pd.DataFrame([Descriptors.CalcMolDescriptors(m) for m in mols])
print(f"  calculados            : {desc.shape[1]}")

desc = desc.replace([np.inf, -np.inf], np.nan).dropna(axis=1, how="any")
print(f"  tras quitar NaN/inf   : {desc.shape[1]}")

desc = desc.loc[:, desc.std() > 1e-8]
print(f"  tras quitar varianza 0: {desc.shape[1]}")

# correlacion alta: se conserva el primero de cada par
corr = desc.corr().abs()
sup = corr.where(np.triu(np.ones(corr.shape), k=1).astype(bool))
fuera = [c for c in sup.columns if (sup[c] > CORR_MAX).any()]
desc = desc.drop(columns=fuera)
print(f"  tras quitar |r| > {CORR_MAX} : {desc.shape[1]}")

# ---------------------------------------------------------------- guardar
meta = df[["inchikey", "molecule_chembl_id", "smiles", "pic50",
           "scaffold", "particion", "fold", "n_medidas", "rango_log"]].copy()

np.save(PROC / "X_fp.npy", X_fp)
np.save(PROC / "bits_activos.npy", mask)
desc.to_parquet(PROC / "X_desc.parquet", index=False)
meta.to_parquet(PROC / "meta.parquet", index=False)

print("\nGuardado")
print(f"  X_fp.npy       : {X_fp.shape}")
print(f"  X_desc.parquet : {desc.shape}")
print(f"  meta.parquet   : {meta.shape}")
print(f"  total features : {X_fp.shape[1] + desc.shape[1]}")

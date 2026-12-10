# -*- coding: utf-8 -*-
"""Resumen de la CV y entrenamiento del modelo final sobre DESARROLLO.

El modelo final es XGBoost con los hiperparametros de la configuracion
finalista de scripts/buscar_hp.py: la de menor RMSE entre las confirmadas
con los 5 folds de scaffold (busqueda_hp.csv, n_folds == 5).

Uso:
  python scripts/resumen_y_final.py                    # escribe en modelos/
  python scripts/resumen_y_final.py --salida otra/dir  # para comprobar sin pisar

Salidas: <salida>/modelo_final.joblib   modelo + scaler + metadatos
         <salida>/modelo_final.json     ficha legible del modelo
         datos/procesados/resumen_cv.csv
"""
import argparse
import json
from datetime import date
from pathlib import Path

import numpy as np, pandas as pd, joblib
from sklearn.preprocessing import StandardScaler
from xgboost import XGBRegressor

SEMILLA = 42
RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"

ap = argparse.ArgumentParser()
ap.add_argument("--salida", type=Path, default=RAIZ / "modelos")
args = ap.parse_args()
args.salida.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------ resumen CV
res = pd.read_csv(PROC / "resultados_cv.csv")
piv = (res.groupby(["modelo", "esquema"])
          .agg(RMSE=("RMSE","mean"), sd=("RMSE","std"), MAE=("MAE","mean"),
               R2=("R2","mean"), rho=("Spearman","mean")).round(3).reset_index())
print("RESUMEN CV (5 folds)\n" + "="*66)
print(piv.to_string(index=False))

print("\nAUTOENGANO del split aleatorio\n" + "="*66)
print(f"{'modelo':<26} {'RMSE scaf':>10} {'RMSE alea':>10} {'dif R2':>8}")
for m in sorted(res.modelo.unique()):
    s = res[(res.modelo==m)&(res.esquema=="scaffold")]
    a = res[(res.modelo==m)&(res.esquema=="aleatorio")]
    if len(s) and len(a):
        print(f"{m:<26} {s.RMSE.mean():>10.3f} {a.RMSE.mean():>10.3f} "
              f"{a.R2.mean()-s.R2.mean():>+8.3f}")

real = res[(res.esquema=="scaffold") & (res.modelo!="0_baseline_media")]
print(f"\nMejor familia con scaffold CV: {real.groupby('modelo').RMSE.mean().idxmin()}")

# --------------------------------------- hiperparametros: finalista de buscar_hp
busq = pd.read_csv(PROC / "busqueda_hp.csv")
confirmadas = busq[busq.n_folds == 5]
assert len(confirmadas), "busqueda_hp.csv no tiene ninguna configuracion confirmada con 5 folds"
fin = confirmadas.sort_values("RMSE").iloc[0]
HP_COLS = ["max_depth", "learning_rate", "n_estimators", "subsample",
           "colsample_bytree", "min_child_weight", "reg_lambda", "reg_alpha"]
ENTEROS = {"max_depth", "n_estimators", "min_child_weight"}
hp = {k: (int(fin[k]) if k in ENTEROS else float(fin[k])) for k in HP_COLS}
rmse_cv, sd_cv = round(float(fin.RMSE), 4), round(float(fin.sd), 3)
print(f"\nFinalista de buscar_hp: cfg {int(fin.cfg)}  RMSE scaffold CV {rmse_cv} +-{sd_cv}")
print(f"  {hp}")

# ------------------------------------------- entrenamiento sobre DESARROLLO
X_fp = np.load(PROC/"X_fp.npy"); X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet"); dev = meta.particion=="dev"
Xd = X_desc[dev.values].to_numpy(np.float32); y = meta.loc[dev,"pic50"].to_numpy(np.float32)
sc = StandardScaler().fit(Xd)
X = np.hstack([X_fp[dev.values], sc.transform(Xd)]).astype(np.float32)

final = XGBRegressor(n_jobs=-1, random_state=SEMILLA, tree_method="hist", **hp)
final.fit(X, y)

joblib.dump({"modelo": final, "scaler": sc, "nombre": "xgboost_ajustado",
             "hp": hp, "n_bits": X_fp.shape[1], "n_desc": Xd.shape[1],
             "rmse_cv_scaffold": rmse_cv, "columnas_desc": list(X_desc.columns)},
            args.salida/"modelo_final.joblib")
ficha = {"modelo": "XGBoost", "hiperparametros": hp,
         "rmse_cv_scaffold": rmse_cv, "sd": sd_cv,
         "entrenado_sobre": f"desarrollo ({len(y)} moleculas)",
         "features": int(X.shape[1]), "fecha": date.today().isoformat()}
json.dump(ficha, open(args.salida/"modelo_final.json", "w", encoding="utf-8"),
          indent=2, ensure_ascii=False)
piv.to_csv(PROC/"resumen_cv.csv", index=False)

print(f"\nGuardado: {args.salida/'modelo_final.joblib'}  ({X.shape[1]} features, {len(y)} moleculas)")
print(f"Guardado: {args.salida/'modelo_final.json'}")
print("Guardado: datos/procesados/resumen_cv.csv")
print("\nEL TEST EXTERNO (1139 moleculas) SIGUE SIN TOCARSE.")

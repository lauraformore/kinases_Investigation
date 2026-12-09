# -*- coding: utf-8 -*-
"""Resumen de la CV y entrenamiento del modelo final sobre DESARROLLO."""
import numpy as np, pandas as pd, joblib
from pathlib import Path
from sklearn.preprocessing import StandardScaler

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"; MODELOS = RAIZ / "modelos"; MODELOS.mkdir(exist_ok=True)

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
mejor = real.groupby("modelo").RMSE.mean().idxmin()
print(f"\nMejor con scaffold CV: {mejor}")

X_fp = np.load(PROC/"X_fp.npy"); X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet"); dev = meta.particion=="dev"
Xd = X_desc[dev.values].to_numpy(np.float32); y = meta.loc[dev,"pic50"].to_numpy(np.float32)
sc = StandardScaler().fit(Xd)
X = np.hstack([X_fp[dev.values], sc.transform(Xd)]).astype(np.float32)

from xgboost import XGBRegressor
final = XGBRegressor(n_estimators=600, learning_rate=0.05, max_depth=7,
                     subsample=0.8, colsample_bytree=0.5, reg_lambda=2.0,
                     n_jobs=-1, random_state=42, tree_method="hist")
final.fit(X, y)
joblib.dump({"modelo": final, "scaler": sc, "nombre": mejor,
             "n_bits": X_fp.shape[1], "n_desc": Xd.shape[1]},
            MODELOS/"modelo_final.joblib")
piv.to_csv(PROC/"resumen_cv.csv", index=False)
print(f"\nGuardado: modelos/modelo_final.joblib  ({X.shape[1]} features, {len(y)} moleculas)")
print("Guardado: datos/procesados/resumen_cv.csv")
print("\nEL TEST EXTERNO (1139 moleculas) SIGUE SIN TOCARSE.")

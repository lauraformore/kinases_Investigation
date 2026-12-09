# -*- coding: utf-8 -*-
"""Genera predicciones out-of-fold (scaffold CV) de cada modelo.
Guardadas una vez, probar ensambles sale gratis.
Salida: datos/procesados/oof_scaffold.parquet"""
import numpy as np, pandas as pd, time
from pathlib import Path
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.base import clone
from xgboost import XGBRegressor
from lightgbm import LGBMRegressor

SEMILLA = 42
PROC = Path(__file__).resolve().parent.parent / "datos" / "procesados"

X_fp = np.load(PROC/"X_fp.npy"); X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet"); dev = (meta.particion=="dev").values
Xfp, Xd = X_fp[dev], X_desc[dev].to_numpy(np.float32)
y = meta.loc[dev,"pic50"].to_numpy(np.float32)
folds = meta.loc[dev,"fold"].to_numpy()

modelos = {
 "ridge": Ridge(alpha=10.0, random_state=SEMILLA),
 "rf": RandomForestRegressor(n_estimators=200, min_samples_leaf=2,
         max_features="sqrt", n_jobs=-1, random_state=SEMILLA),
 "xgb": XGBRegressor(n_estimators=600, learning_rate=0.05, max_depth=7,
         subsample=0.8, colsample_bytree=0.5, reg_lambda=2.0,
         n_jobs=-1, random_state=SEMILLA, tree_method="hist"),
 "lgbm": LGBMRegressor(n_estimators=700, learning_rate=0.05, num_leaves=63,
         colsample_bytree=0.5, subsample=0.8, subsample_freq=1,
         reg_lambda=2.0, n_jobs=-1, random_state=SEMILLA, verbose=-1),
}

oof = pd.DataFrame({"y": y, "fold": folds})
for nombre, m in modelos.items():
    t0 = time.time(); pred = np.zeros(len(y), np.float32)
    for f in sorted(set(folds)):
        tr, va = folds != f, folds == f
        sc = StandardScaler().fit(Xd[tr])
        Xtr = np.hstack([Xfp[tr], sc.transform(Xd[tr])]).astype(np.float32)
        Xva = np.hstack([Xfp[va], sc.transform(Xd[va])]).astype(np.float32)
        pred[va] = clone(m).fit(Xtr, y[tr]).predict(Xva)
    oof[nombre] = pred
    rmse = np.sqrt(((pred-y)**2).mean())
    print(f"  {nombre:<6} RMSE OOF {rmse:.4f}  ({time.time()-t0:.0f}s)")

oof.to_parquet(PROC/"oof_scaffold.parquet", index=False)
print(f"\nGuardado oof_scaffold.parquet ({len(oof)} filas)")

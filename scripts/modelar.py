# -*- coding: utf-8 -*-
"""
Capitulo 06 - Modelado.

Compara modelos de menor a mayor complejidad con DOS esquemas de validacion:
  A) GroupKFold(5) por scaffold  -> la cifra honesta
  B) KFold(5) aleatorio          -> la cifra optimista, para cuantificar el autoengano

Solo se usa la particion DESARROLLO. El test externo no se toca.

Salida: datos/procesados/resultados_cv.csv
        modelos/modelo_final.joblib
"""

import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import joblib

from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")

SEMILLA = 42
N_FOLDS = 5
RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"
MODELOS = RAIZ / "modelos"
MODELOS.mkdir(exist_ok=True)

# ----------------------------------------------------------------- datos
X_fp = np.load(PROC / "X_fp.npy")
X_desc = pd.read_parquet(PROC / "X_desc.parquet")
meta = pd.read_parquet(PROC / "meta.parquet")

dev = meta.particion == "dev"
print(f"desarrollo: {dev.sum()} moleculas   test externo (sellado): {(~dev).sum()}")

X_fp_d = X_fp[dev.values]
X_desc_d = X_desc[dev.values].to_numpy(dtype=np.float32)
y = meta.loc[dev, "pic50"].to_numpy(dtype=np.float32)
fold_scaffold = meta.loc[dev, "fold"].to_numpy()
print(f"features: {X_fp_d.shape[1]} bits + {X_desc_d.shape[1]} descriptores")


def construir_modelos():
    m = {
        "0_baseline_media": "BASELINE",
        "1_ridge": Ridge(alpha=10.0, random_state=SEMILLA),
        "2_random_forest": RandomForestRegressor(
            n_estimators=200, min_samples_leaf=2, max_features="sqrt",
            n_jobs=-1, random_state=SEMILLA),
        "3_hist_gradient_boosting": HistGradientBoostingRegressor(
            max_iter=300, learning_rate=0.08, max_leaf_nodes=31,
            l2_regularization=1.0, max_features=0.25,
            early_stopping=True, n_iter_no_change=20,
            validation_fraction=0.1, random_state=SEMILLA),
    }
    try:
        from xgboost import XGBRegressor
        m["4_xgboost"] = XGBRegressor(
            n_estimators=600, learning_rate=0.05, max_depth=7,
            subsample=0.8, colsample_bytree=0.5, reg_lambda=2.0,
            n_jobs=-1, random_state=SEMILLA, tree_method="hist")
    except ImportError:
        print("  (xgboost no disponible, se omite)")
    try:
        from lightgbm import LGBMRegressor
        m["5_lightgbm"] = LGBMRegressor(
            n_estimators=700, learning_rate=0.05, num_leaves=63,
            colsample_bytree=0.5, subsample=0.8, subsample_freq=1,
            reg_lambda=2.0, n_jobs=-1, random_state=SEMILLA, verbose=-1)
    except ImportError:
        print("  (lightgbm no disponible, se omite)")
    return m


def metricas(y_true, y_pred):
    return {
        "RMSE": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "MAE": float(mean_absolute_error(y_true, y_pred)),
        "R2": float(r2_score(y_true, y_pred)),
        "Spearman": float(spearmanr(y_true, y_pred).statistic),
    }


def evaluar(nombre, modelo, folds, esquema):
    filas = []
    for f in sorted(set(folds)):
        tr, va = folds != f, folds == f
        # escalado ajustado SOLO con train
        sc = StandardScaler().fit(X_desc_d[tr])
        Xtr = np.hstack([X_fp_d[tr], sc.transform(X_desc_d[tr])]).astype(np.float32)
        Xva = np.hstack([X_fp_d[va], sc.transform(X_desc_d[va])]).astype(np.float32)

        if modelo == "BASELINE":
            pred = np.full(va.sum(), y[tr].mean(), dtype=np.float32)
        else:
            from sklearn.base import clone
            m = clone(modelo).fit(Xtr, y[tr])
            pred = m.predict(Xva)

        r = metricas(y[va], pred)
        r.update({"modelo": nombre, "esquema": esquema, "fold": int(f),
                  "n_val": int(va.sum())})
        filas.append(r)
    return filas


# ------------------------------------------------------------ evaluacion
if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--modelo", required=True)
    ap.add_argument("--esquema", required=True, choices=["scaffold", "aleatorio"])
    args = ap.parse_args()

    if args.esquema == "scaffold":
        folds = fold_scaffold
    else:
        folds = np.zeros(len(y), dtype=int)
        for i, (_, idx) in enumerate(KFold(N_FOLDS, shuffle=True,
                                           random_state=SEMILLA).split(y)):
            folds[idx] = i

    modelo = construir_modelos()[args.modelo]
    t0 = time.time()
    filas = evaluar(args.modelo, modelo, folds, args.esquema)
    d = pd.DataFrame(filas)
    print(f"{args.modelo:<26} [{args.esquema:>9}]  "
          f"RMSE {d.RMSE.mean():.3f} +-{d.RMSE.std():.3f}   "
          f"R2 {d.R2.mean():>6.3f}   rho {d.Spearman.mean():.3f}   "
          f"({time.time()-t0:.0f}s)")

    out = PROC / "resultados_cv.csv"
    if out.exists():
        prev = pd.read_csv(out)
        prev = prev[~((prev.modelo == args.modelo) &
                      (prev.esquema == args.esquema))]
        d = pd.concat([prev, d], ignore_index=True)
    d.to_csv(out, index=False)
    print(f"  acumulado en resultados_cv.csv ({len(d)} filas)")

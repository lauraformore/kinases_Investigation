# -*- coding: utf-8 -*-
"""Busqueda aleatoria de hiperparametros de XGBoost sobre DESARROLLO.
Criba con 3 folds (0,1,2) para abaratar; el finalista se confirma con los 5.
Uso: python scripts/buscar_hp.py --inicio 0 --n 4
Acumula en datos/procesados/busqueda_hp.csv"""
import argparse, time, json
import numpy as np, pandas as pd
from pathlib import Path
from sklearn.preprocessing import StandardScaler
from xgboost import XGBRegressor

SEMILLA = 42
PROC = Path(__file__).resolve().parent.parent / "datos" / "procesados"

ap = argparse.ArgumentParser()
ap.add_argument("--inicio", type=int, default=0)
ap.add_argument("--n", type=int, default=4)
ap.add_argument("--folds", type=int, nargs="+", default=[0, 1, 2])
args = ap.parse_args()

X_fp = np.load(PROC/"X_fp.npy"); X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet"); dev = (meta.particion=="dev").values
Xfp, Xd = X_fp[dev], X_desc[dev].to_numpy(np.float32)
y = meta.loc[dev,"pic50"].to_numpy(np.float32)
folds = meta.loc[dev,"fold"].to_numpy()

# rejilla muestreada con semilla fija -> reproducible y troceable
rng = np.random.default_rng(SEMILLA)
TODAS = []
for _ in range(40):
    TODAS.append(dict(
        max_depth=int(rng.choice([4,5,6,7,8,10])),
        learning_rate=float(rng.choice([0.02,0.03,0.05,0.08])),
        n_estimators=int(rng.choice([400,600,900,1400])),
        subsample=float(rng.choice([0.6,0.8,1.0])),
        colsample_bytree=float(rng.choice([0.2,0.3,0.5,0.8])),
        min_child_weight=int(rng.choice([1,3,5,10])),
        reg_lambda=float(rng.choice([1.0,2.0,5.0,10.0])),
        reg_alpha=float(rng.choice([0.0,0.1,1.0])),
    ))

def evaluar(hp, folds_usar):
    errs = []
    for f in folds_usar:
        tr, va = folds != f, folds == f
        sc = StandardScaler().fit(Xd[tr])
        Xtr = np.hstack([Xfp[tr], sc.transform(Xd[tr])]).astype(np.float32)
        Xva = np.hstack([Xfp[va], sc.transform(Xd[va])]).astype(np.float32)
        m = XGBRegressor(n_jobs=-1, random_state=SEMILLA,
                         tree_method="hist", **hp).fit(Xtr, y[tr])
        errs.append(float(np.sqrt(((m.predict(Xva)-y[va])**2).mean())))
    return float(np.mean(errs)), float(np.std(errs))

filas = []
for i in range(args.inicio, min(args.inicio+args.n, len(TODAS))):
    hp = TODAS[i]; t0 = time.time()
    r, sd = evaluar(hp, args.folds)
    print(f"  cfg {i:>2}  RMSE {r:.4f} +-{sd:.3f}  ({time.time()-t0:.0f}s)  "
          f"d={hp['max_depth']} lr={hp['learning_rate']} n={hp['n_estimators']} "
          f"col={hp['colsample_bytree']} mcw={hp['min_child_weight']}")
    filas.append({"cfg": i, "RMSE": r, "sd": sd,
                  "n_folds": len(args.folds), **hp})
    # guardar tras CADA configuracion: si se corta, no se pierde nada
    out = PROC/"busqueda_hp.csv"
    d = pd.DataFrame(filas)
    if out.exists():
        prev = pd.read_csv(out)
        d = pd.concat([prev[~prev.cfg.isin(d.cfg)], d], ignore_index=True)
    d.sort_values("cfg").to_csv(out, index=False)

print(f"acumulado: {len(pd.read_csv(PROC/'busqueda_hp.csv'))} configuraciones")

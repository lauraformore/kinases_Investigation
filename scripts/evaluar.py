# -*- coding: utf-8 -*-
"""
Capitulo 07 - Evaluacion sobre el TEST EXTERNO.

Este script se ejecuta UNA SOLA VEZ. El test externo (1139 moleculas,
436 scaffolds nunca vistos) estuvo sellado desde la particion.

Salidas: datos/procesados/predicciones_test.parquet
         datos/procesados/metricas_test.json
         figuras/*.png
"""
import json
import numpy as np, pandas as pd, joblib
from pathlib import Path
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from scipy.stats import spearmanr, pearsonr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ/"datos"/"procesados"; FIG = RAIZ/"figuras"; FIG.mkdir(exist_ok=True)

SEMILLA_BOOTSTRAP = 42
N_BOOTSTRAP = 2000

X_fp = np.load(PROC/"X_fp.npy"); X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet")
dev = (meta.particion == "dev").values; test = ~dev

bundle = joblib.load(RAIZ/"modelos"/"modelo_final.joblib")
modelo, sc = bundle["modelo"], bundle["scaler"]
print(f"modelo: {bundle['nombre']}   RMSE esperado (CV): {bundle['rmse_cv_scaffold']:.3f}")
print(f"test externo: {test.sum()} moleculas, "
      f"{meta.loc[test,'scaffold'].nunique()} scaffolds\n")

Xt = np.hstack([X_fp[test], sc.transform(X_desc[test].to_numpy(np.float32))]).astype(np.float32)
y = meta.loc[test, "pic50"].to_numpy(np.float32)
pred = modelo.predict(Xt)

# ------------------------------------------------------ metricas globales
rmse = float(np.sqrt(mean_squared_error(y, pred)))
met = {
    "n": int(test.sum()),
    "n_scaffolds": int(meta.loc[test, "scaffold"].nunique()),
    "RMSE": rmse,
    "MAE": float(mean_absolute_error(y, pred)),
    "R2": float(r2_score(y, pred)),
    "Pearson": float(pearsonr(y, pred).statistic),
    "Spearman": float(spearmanr(y, pred).statistic),
    "RMSE_esperado_CV": bundle["rmse_cv_scaffold"],
    "factor_error_concentracion": float(10 ** rmse),
}
print("METRICAS SOBRE TEST EXTERNO")
print("=" * 50)
for k, v in met.items():
    print(f"  {k:<28} {v:.4f}" if isinstance(v, float) else f"  {k:<28} {v}")

# ------------------------------------- incertidumbre: bootstrap por scaffold
# Un RMSE sin intervalo no se puede comparar con un umbral. Y el remuestreo
# tiene que ser POR SCAFFOLD, no por molecula: dentro de una familia las
# moleculas son casi gemelas y sus errores estan correlacionados, asi que
# remuestrear moleculas sueltas trataria 1139 datos como si fueran
# independientes y daria un intervalo artificialmente estrecho.
scaf_test = meta.loc[test, "scaffold"].to_numpy()
familias = np.unique(scaf_test)
indices_por_familia = {s: np.where(scaf_test == s)[0] for s in familias}
rng_bs = np.random.default_rng(SEMILLA_BOOTSTRAP)

boot = {"RMSE": [], "R2": [], "Spearman": []}
for _ in range(N_BOOTSTRAP):
    elegidas = rng_bs.choice(familias, size=len(familias), replace=True)
    idx = np.concatenate([indices_por_familia[s] for s in elegidas])
    yb, pb = y[idx], pred[idx]
    boot["RMSE"].append(float(np.sqrt(mean_squared_error(yb, pb))))
    boot["R2"].append(float(r2_score(yb, pb)))
    boot["Spearman"].append(float(spearmanr(yb, pb).statistic))

print(f"\nINCERTIDUMBRE  (bootstrap por scaffold, {N_BOOTSTRAP} remuestreos,")
print(f"                {len(familias)} familias remuestreadas con reemplazo)")
print("=" * 50)
met["intervalos_95"] = {}
for k, vals in boot.items():
    lo, hi = np.percentile(vals, [2.5, 97.5])
    met["intervalos_95"][k] = [round(float(lo), 4), round(float(hi), 4)]
    print(f"  {k:<10} {met[k]:.3f}   IC95% [{lo:.3f}, {hi:.3f}]   "
          f"anchura {hi-lo:.3f}")
print("\n  El intervalo mide cuanto dependen estas cifras de QUE familias")
print("  cayeron en el test, no del ruido de medida.")

# -------------------------------------------- dominio de aplicabilidad
# similitud de Tanimoto al vecino mas cercano del entrenamiento
A = X_fp[test].astype(np.float32); B = X_fp[dev].astype(np.float32)
inter = A @ B.T
a = A.sum(1)[:, None]; b = B.sum(1)[None, :]
tan = inter / (a + b - inter + 1e-9)
sim_max = tan.max(1)
del tan, inter

df = pd.DataFrame({
    "molecule_chembl_id": meta.loc[test, "molecule_chembl_id"].values,
    "smiles": meta.loc[test, "smiles"].values,
    "scaffold": meta.loc[test, "scaffold"].values,
    "pic50_real": y, "pic50_pred": pred,
    "error": pred - y, "abs_error": np.abs(pred - y),
    "similitud_max_train": sim_max,
})

print("\nDOMINIO DE APLICABILIDAD (Tanimoto al vecino mas cercano)")
print("=" * 50)
bins = [0, .3, .4, .5, .6, 1.01]
etq = ["<0.30 (lejos)", "0.30-0.40", "0.40-0.50", "0.50-0.60", ">0.60 (cerca)"]
df["banda_sim"] = pd.cut(df.similitud_max_train, bins=bins, labels=etq)
res_ad = df.groupby("banda_sim", observed=True).agg(
    n=("error", "size"),
    RMSE=("error", lambda e: float(np.sqrt((e**2).mean()))),
    MAE=("abs_error", "mean")).round(3)
print(res_ad.to_string())
met["dominio_aplicabilidad"] = res_ad.reset_index().astype(str).to_dict("records")

# ------------------------------------------------ regresion a la media
print("\nREGRESION A LA MEDIA (error por tramo de potencia real)")
print("=" * 50)
df["tramo"] = pd.cut(df.pic50_real, [0, 5, 6, 7, 8, 9, 12],
                     labels=["<5", "5-6", "6-7", "7-8", "8-9", ">9"])
rm = df.groupby("tramo", observed=True).agg(
    n=("error", "size"), sesgo_medio=("error", "mean"),
    RMSE=("error", lambda e: float(np.sqrt((e**2).mean())))).round(3)
print(rm.to_string())
print("\n  sesgo negativo = el modelo SUBESTIMA ese tramo")
met["regresion_a_la_media"] = rm.reset_index().astype(str).to_dict("records")

# ---------------------------------------------------- peores predicciones
print("\n10 PEORES PREDICCIONES")
print("=" * 50)
peores = df.nlargest(10, "abs_error")
print(peores[["molecule_chembl_id", "pic50_real", "pic50_pred",
              "abs_error", "similitud_max_train"]].round(3).to_string(index=False))

# ----------------------------------------------------------- figuras
fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
s = ax[0].scatter(y, pred, c=sim_max, s=14, cmap="viridis", alpha=.6)
lim = [3.5, 11.5]
ax[0].plot(lim, lim, "k--", lw=1)
ax[0].plot(lim, [v+1 for v in lim], "k:", lw=.7)
ax[0].plot(lim, [v-1 for v in lim], "k:", lw=.7)
ax[0].set(xlim=lim, ylim=lim, xlabel="pIC50 observado", ylabel="pIC50 predicho",
          title=f"Test externo (n={len(y)})  RMSE={rmse:.3f}  R2={met['R2']:.3f}")
plt.colorbar(s, ax=ax[0], label="similitud al train")
ax[1].scatter(y, pred - y, s=14, alpha=.5, color="#c44")
ax[1].axhline(0, color="k", lw=1); ax[1].axhline(1, color="k", ls=":", lw=.7)
ax[1].axhline(-1, color="k", ls=":", lw=.7)
ax[1].set(xlabel="pIC50 observado", ylabel="residuo (pred - real)",
          title="Residuos: la pendiente delata regresion a la media")
plt.tight_layout(); plt.savefig(FIG/"test_predicho_vs_observado.png", dpi=140)

fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
ax[0].hist(sim_max, bins=40, color="#47a")
ax[0].set(xlabel="Tanimoto al vecino mas cercano del train",
          ylabel="moleculas", title="Dominio de aplicabilidad")
res_ad.RMSE.plot(kind="bar", ax=ax[1], color="#a74", rot=20)
ax[1].axhline(rmse, color="k", ls="--", lw=1, label=f"RMSE global {rmse:.2f}")
ax[1].set(ylabel="RMSE", xlabel="", title="El error crece al alejarse del train")
ax[1].legend()
plt.tight_layout(); plt.savefig(FIG/"test_dominio_aplicabilidad.png", dpi=140)

df.drop(columns=["banda_sim", "tramo"]).to_parquet(PROC/"predicciones_test.parquet", index=False)
json.dump(met, open(PROC/"metricas_test.json", "w"), indent=2, ensure_ascii=False)
print(f"\nGuardado: predicciones_test.parquet, metricas_test.json, figuras/*.png")
print("\nEL TEST EXTERNO QUEDA CONSUMIDO. No se vuelve a usar para decidir nada.")

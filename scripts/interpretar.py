# -*- coding: utf-8 -*-
"""
Capitulo 08 - Interpretabilidad.

SHAP sobre el modelo final: que empuja la prediccion hacia mas o menos potencia.
Los bits de fingerprint se traducen de vuelta a fragmentos moleculares para que
la salida le sirva a un quimico, no solo al modelo.

Salidas: datos/procesados/shap_importancias.csv
         datos/procesados/fragmentos_top.csv
         figuras/shap_*.png
"""
import numpy as np, pandas as pd, joblib, shap
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, Draw
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
RDLogger.DisableLog("rdApp.*")

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ/"datos"/"procesados"; FIG = RAIZ/"figuras"; FIG.mkdir(exist_ok=True)

X_fp = np.load(PROC/"X_fp.npy"); mask = np.load(PROC/"bits_activos.npy")
X_desc = pd.read_parquet(PROC/"X_desc.parquet")
meta = pd.read_parquet(PROC/"meta.parquet")
test = (meta.particion == "test").values

b = joblib.load(RAIZ/"modelos"/"modelo_final.joblib")
modelo, sc = b["modelo"], b["scaler"]

X = np.hstack([X_fp[test], sc.transform(X_desc[test].to_numpy(np.float32))]).astype(np.float32)
n_bits = X_fp.shape[1]

# nombres: bit original de Morgan + nombre del descriptor
bits_orig = np.where(mask)[0]
nombres = [f"bit_{i}" for i in bits_orig] + list(X_desc.columns)
tipo = ["fingerprint"]*n_bits + ["descriptor"]*X_desc.shape[1]

print(f"SHAP sobre {test.sum()} moleculas del test, {X.shape[1]} features...")
# shap 0.49 no lee el formato de XGBoost 3.x; se usa el calculo nativo de
# XGBoost (pred_contribs=True), que da valores SHAP exactos para arboles.
import xgboost as xgb
contrib = modelo.get_booster().predict(xgb.DMatrix(X), pred_contribs=True)
sv, base = contrib[:, :-1], contrib[:, -1]
print(f"  listo  (valor base = {base[0]:.3f})")

imp = pd.DataFrame({
    "feature": nombres, "tipo": tipo,
    "shap_abs_medio": np.abs(sv).mean(0),
    "shap_medio": sv.mean(0),
    "frecuencia": np.r_[X_fp[test].mean(0), np.full(X_desc.shape[1], np.nan)],
}).sort_values("shap_abs_medio", ascending=False)
imp.to_csv(PROC/"shap_importancias.csv", index=False)

print("\nTOP 20 FEATURES POR IMPACTO MEDIO |SHAP|")
print("="*72)
print(imp.head(20).round(4).to_string(index=False))

print("\nPESO RELATIVO POR TIPO")
print("="*72)
g = imp.groupby("tipo").shap_abs_medio.agg(["sum","mean","count"]).round(4)
g["pct_impacto"] = (g["sum"]/g["sum"].sum()*100).round(1)
print(g.to_string())

# ------------------------------------- traducir bits a fragmentos quimicos
print("\nTRADUCCION DE BITS A FRAGMENTOS")
print("="*72)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
dev_smiles = meta.loc[meta.particion == "dev", "smiles"].tolist()

top_bits = imp[imp.tipo == "fingerprint"].head(15)
bit_objetivo = {int(f.split("_")[1]) for f in top_bits.feature}
ejemplos = {}
for smi in dev_smiles:
    if len(ejemplos) == len(bit_objetivo):
        break
    m = Chem.MolFromSmiles(smi)
    ao = rdFingerprintGenerator.AdditionalOutput(); ao.AllocateBitInfoMap()
    gen.GetFingerprint(m, additionalOutput=ao)
    for bit, envs in ao.GetBitInfoMap().items():
        if bit in bit_objetivo and bit not in ejemplos:
            atom, rad = envs[0]
            env = Chem.FindAtomEnvironmentOfRadiusN(m, rad, atom) if rad else None
            if env:
                sub = Chem.PathToSubmol(m, env)
                frag = Chem.MolToSmiles(sub)
            else:
                frag = m.GetAtomWithIdx(atom).GetSymbol()
            ejemplos[bit] = {"fragmento_smarts": frag, "radio": rad,
                             "molecula_ejemplo": smi}

filas = []
for _, r in top_bits.iterrows():
    bit = int(r.feature.split("_")[1])
    e = ejemplos.get(bit, {})
    filas.append({"bit": bit, "shap_abs_medio": round(r.shap_abs_medio, 4),
                  "shap_medio": round(r.shap_medio, 4),
                  "direccion": "sube potencia" if r.shap_medio > 0 else "baja potencia",
                  "presente_en_pct_test": round(r.frecuencia*100, 1),
                  "fragmento": e.get("fragmento_smarts", "?"),
                  "radio": e.get("radio", "?")})
frag = pd.DataFrame(filas)
frag.to_csv(PROC/"fragmentos_top.csv", index=False)
print(frag.to_string(index=False))

# ----------------------------------------------------------------- figuras
plt.figure(figsize=(9, 7))
t = imp.head(20).iloc[::-1]
col = ["#2a7" if v > 0 else "#c44" for v in t.shap_medio]
plt.barh(range(len(t)), t.shap_abs_medio, color=col)
plt.yticks(range(len(t)), t.feature, fontsize=8)
plt.xlabel("|SHAP| medio (impacto en pIC50)")
plt.title("Top 20 features — verde: sube potencia · rojo: baja potencia")
plt.tight_layout(); plt.savefig(FIG/"shap_top20.png", dpi=140)

def beeswarm(idx, nombres_sub, titulo, fichero):
    """Dispersion de valores SHAP por feature, coloreada por valor de la feature."""
    fig, ax = plt.subplots(figsize=(9.5, 6))
    rng = np.random.default_rng(0)
    for k, j in enumerate(idx):
        vals = sv[:, j]
        y_pos = k + rng.uniform(-0.18, 0.18, len(vals))
        ax.scatter(vals, y_pos, c=X[:, j], cmap="coolwarm", s=5, alpha=.55)
    ax.axvline(0, color="k", lw=.8)
    ax.set_yticks(range(len(idx)))
    ax.set_yticklabels(nombres_sub, fontsize=8)
    ax.set_xlabel("valor SHAP (contribucion a pIC50)")
    ax.set_title(titulo)
    sm = plt.cm.ScalarMappable(cmap="coolwarm"); sm.set_array([])
    plt.colorbar(sm, ax=ax, label="valor de la feature (bajo -> alto)")
    plt.tight_layout(); plt.savefig(FIG/fichero, dpi=140); plt.close()

orden_fp = imp[imp.tipo == "fingerprint"].head(15)
idx_fp = [nombres.index(f) for f in orden_fp.feature][::-1]
beeswarm(idx_fp, list(orden_fp.feature)[::-1],
         "SHAP - fingerprints (azul: fragmento ausente / rojo: presente)",
         "shap_fingerprints.png")

orden_d = imp[imp.tipo == "descriptor"].head(15)
idx_d = [nombres.index(f) for f in orden_d.feature][::-1]
beeswarm(idx_d, list(orden_d.feature)[::-1],
         "SHAP - descriptores fisicoquimicos", "shap_descriptores.png")

print("\nGuardado: shap_importancias.csv, fragmentos_top.csv, figuras/shap_*.png")

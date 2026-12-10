# -*- coding: utf-8 -*-
"""
P2 - Validacion externa con inhibidores de EGFR aprobados por la FDA.

Fuente: quinasas/FDA-approved-small-molecule-PKIs_*.csv
        (Robert Roskoski Jr., Blue Ridge Institute for Medical Research)

AVISO IMPORTANTE SOBRE LA COMPARACION
El archivo de la FDA trae pKi, no pIC50. Son escalas parientes pero no
intercambiables (ver cap. 02). Por eso la metrica principal aqui es la
CORRELACION DE RANGOS (Spearman): se comprueba si el modelo ORDENA bien
los farmacos de menos a mas potente, no si acierta el valor absoluto.
Un RMSE entre pIC50 predicho y pKi tabulado no seria interpretable.

OJO CON EL FILTRO: 'VEGFR' contiene 'EGFR' como subcadena. VEGFR es otra
quinasa. El patron exige que EGFR no vaya precedido de V.

Uso:
    python scripts/validacion_fda.py
Requiere salida a internet para pedir los SMILES a ChEMBL. Si no hay red,
crea quinasas/smiles_fda.csv con columnas Drug,smiles y el script lo usa.
"""
import re, sys, time, json
from pathlib import Path

import numpy as np, pandas as pd, joblib, requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr

RDLogger.DisableLog("rdApp.*")
RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ/"datos"/"procesados"; FIG = RAIZ/"figuras"; FIG.mkdir(exist_ok=True)
CACHE = RAIZ/"quinasas"/"smiles_fda.csv"

# ------------------------------------------------- 1. leer la tabla FDA
csv = next(RAIZ.glob("quinasas/FDA-approved-small-molecule-PKIs*.csv"))
d = pd.read_csv(csv, sep=";", skiprows=1, encoding="latin-1").dropna(subset=["Drug"])
d["Drug"] = d.Drug.str.strip()
d["pKi"] = pd.to_numeric(d["pKi"].astype(str).str.replace(",", "."), errors="coerce")

patron = re.compile(r"(?<!V)EGFR|ERBB\s*1|HER1", re.I)
# fillna ANTES del astype: desde pandas 3.0 astype(str) deja los ausentes como
# NaN (float) en vez de convertirlos al literal "nan", y re.search revienta.
_dianas = d["Primary targets"].fillna("").astype(str)
fda = d[_dianas.apply(lambda s: bool(patron.search(s)))].copy()
fda = fda.dropna(subset=["pKi"])
print(f"Inhibidores de EGFR aprobados por la FDA con pKi: {len(fda)}")
print("  " + ", ".join(fda.Drug))

# --------------------------------------------------- 2. obtener SMILES
# La lista de servidores y el failover viven en descargar_chembl.py, para no
# tener dos sitios donde actualizar la direccion de la API.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from descargar_chembl import elegir_host, RUTA_API   # noqa: E402


def smiles_de_chembl(host, nombre):
    url = f"{host}{RUTA_API}/molecule/search.json"
    try:
        r = requests.get(url, params={"q": nombre, "limit": 5}, timeout=30)
        if r.status_code != 200:
            return None
        for mol in r.json().get("molecules", []):
            st = mol.get("molecule_structures") or {}
            smi = st.get("canonical_smiles")
            if smi:
                return smi
    except requests.RequestException:
        return None
    return None

if CACHE.exists():
    cache = pd.read_csv(CACHE).set_index("Drug").smiles.to_dict()
    print(f"\nSMILES leidos de {CACHE.name}")
else:
    cache = {}
    print()
    host, _ = elegir_host()
    print("\nPidiendo SMILES a ChEMBL...")
    for n in fda.Drug:
        cache[n] = smiles_de_chembl(host, n)
        print(f"  {n:<16} {'ok' if cache[n] else 'NO ENCONTRADO'}")
        time.sleep(0.3)
    pd.DataFrame({"Drug": list(cache), "smiles": list(cache.values())}).to_csv(CACHE, index=False)
    print(f"  guardados en {CACHE.name}")

fda["smiles_bruto"] = fda.Drug.map(cache)
faltan = fda[fda.smiles_bruto.isna()]
if len(faltan):
    print(f"\nSin SMILES ({len(faltan)}): {', '.join(faltan.Drug)}")
    print("Anade sus SMILES a mano en quinasas/smiles_fda.csv y vuelve a ejecutar.")
fda = fda.dropna(subset=["smiles_bruto"])
if fda.empty:
    sys.exit("No hay ninguna molecula con SMILES. Nada que validar.")

# -------------------- 3. estandarizar IGUAL que en el capitulo 03
_frag = rdMolStandardize.LargestFragmentChooser(); _neu = rdMolStandardize.Uncharger()
def estandarizar(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None, None
    try:
        m = rdMolStandardize.Cleanup(m); m = _frag.choose(m)
        m = _neu.uncharge(m); m = rdMolStandardize.Cleanup(m)
    except Exception: return None, None
    return Chem.MolToSmiles(m), Chem.MolToInchiKey(m)

est = [estandarizar(s) for s in fda.smiles_bruto]
fda["smiles"] = [e[0] for e in est]; fda["inchikey"] = [e[1] for e in est]
fda = fda.dropna(subset=["smiles"])

# ------------- 4. ¿estaban ya en el entrenamiento? (deja de ser externo)
meta = pd.read_parquet(PROC/"meta.parquet")
vistas = set(meta.loc[meta.particion == "dev", "inchikey"])
en_test = set(meta.loc[meta.particion == "test", "inchikey"])
fda["estado"] = ["EN ENTRENAMIENTO" if k in vistas else
                 ("en test externo" if k in en_test else "nunca vista")
                 for k in fda.inchikey]
print("\nSolapamiento con el dataset:")
print(fda.estado.value_counts().to_string())

# ----------------------------- 5. features IGUAL que en el capitulo 05
mask = np.load(PROC/"bits_activos.npy")
cols_desc = list(pd.read_parquet(PROC/"X_desc.parquet").columns)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
mols = [Chem.MolFromSmiles(s) for s in fda.smiles]
Xfp = np.array([gen.GetFingerprintAsNumPy(m) for m in mols], dtype=np.uint8)[:, mask]
desc = pd.DataFrame([Descriptors.CalcMolDescriptors(m) for m in mols])
desc = desc.reindex(columns=cols_desc).replace([np.inf, -np.inf], np.nan).fillna(0.0)

b = joblib.load(RAIZ/"modelos"/"modelo_final.joblib")
X = np.hstack([Xfp, b["scaler"].transform(desc.to_numpy(np.float32))]).astype(np.float32)
fda["pic50_pred"] = b["modelo"].predict(X)

# ------------------------------------------------------- 6. resultados
fda = fda.sort_values("pKi", ascending=False)
out = fda[["Drug", "Primary targets", "pKi", "pic50_pred", "estado"]].copy()
out["rank_real"] = out.pKi.rank(ascending=False).astype(int)
out["rank_pred"] = out.pic50_pred.rank(ascending=False).astype(int)
print("\nPREDICCIONES")
print("="*78)
print(out.round(2).to_string(index=False))

rho = spearmanr(fda.pKi, fda.pic50_pred)
r = pearsonr(fda.pKi, fda.pic50_pred)
print(f"\nSpearman rho = {rho.statistic:.3f}  (p = {rho.pvalue:.3f})   n = {len(fda)}")
print(f"Pearson   r  = {r.statistic:.3f}")

nuevas = fda[fda.estado != "EN ENTRENAMIENTO"]
if len(nuevas) >= 3:
    rn = spearmanr(nuevas.pKi, nuevas.pic50_pred)
    print(f"Solo las no vistas en entrenamiento (n={len(nuevas)}): rho = {rn.statistic:.3f}")

plt.figure(figsize=(7.5, 6.5))
for est_, mk in [("EN ENTRENAMIENTO", "s"), ("en test externo", "^"), ("nunca vista", "o")]:
    s = fda[fda.estado == est_]
    if len(s):
        plt.scatter(s.pKi, s.pic50_pred, marker=mk, s=90, label=est_, alpha=.8)
for _, f_ in fda.iterrows():
    plt.annotate(f_.Drug, (f_.pKi, f_.pic50_pred), fontsize=7.5,
                 xytext=(4, 4), textcoords="offset points")
lim = [6.5, 10.5]; plt.plot(lim, lim, "k--", lw=1)
plt.xlabel("pKi tabulado (FDA / Roskoski)"); plt.ylabel("pIC50 predicho por el modelo")
plt.title(f"Inhibidores de EGFR aprobados por la FDA\nSpearman rho = {rho.statistic:.3f} (n={len(fda)})")
plt.legend(fontsize=8); plt.tight_layout()
plt.savefig(FIG/"validacion_fda.png", dpi=140)

out.to_csv(PROC/"validacion_fda.csv", index=False)
json.dump({"n": int(len(fda)), "spearman": float(rho.statistic),
           "pvalue": float(rho.pvalue), "pearson": float(r.statistic),
           "nota": "pKi tabulado vs pIC50 predicho: escalas distintas, "
                   "la metrica valida es el orden, no el valor absoluto"},
          open(PROC/"validacion_fda.json", "w"), indent=2, ensure_ascii=False)
print("\nGuardado: validacion_fda.csv, validacion_fda.json, figuras/validacion_fda.png")

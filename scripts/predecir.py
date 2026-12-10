# -*- coding: utf-8 -*-
"""
Predecir pIC50 frente a EGFR para moleculas nuevas.

Este es el script que usa el modelo para lo que fue construido: priorizar que
compuestos sintetizar. Cada prediccion viene acompanada de su similitud al
conjunto de entrenamiento y de la advertencia correspondiente, porque sin eso
una prediccion fuera de dominio parece igual de fiable que una buena.

Uso:
    python scripts/predecir.py "CCOc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC"
    python scripts/predecir.py --fichero mis_moleculas.smi
    python scripts/predecir.py --fichero candidatos.csv --columna smiles --salida pred.csv

El fichero puede ser .smi (un SMILES por linea, opcionalmente con nombre
separado por espacio o tabulador) o .csv (hay que indicar --columna).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import joblib

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"

# Las bandas de fiabilidad NO se escriben aqui: se leen de metricas_test.json,
# que es lo que produjo evaluar.py sobre el test externo. Tenerlas copiadas a
# mano garantiza que algun dia el modelo cambie y las bandas no, y entonces el
# script daria una fiabilidad que no corresponde a este modelo.
LIMITES = {           # etiqueta de evaluar.py -> (minimo, maximo) de Tanimoto
    "<0.30 (lejos)": (0.00, 0.30),
    "0.30-0.40":     (0.30, 0.40),
    "0.40-0.50":     (0.40, 0.50),
    "0.50-0.60":     (0.50, 0.60),
    ">0.60 (cerca)": (0.60, 1.01),
}
# Como se traduce el RMSE de una banda a un veredicto legible.
def _etiqueta(rmse):
    if rmse < 0.85:
        return "fiable", "Dentro del dominio."
    if rmse < 1.05:
        return "con reservas", "Borde del dominio."
    if rmse < 1.25:
        return "poco fiable", "Fuera del dominio."
    return "no usar", "Muy lejos de lo conocido."


def cargar_bandas():
    """Lee el dominio de aplicabilidad medido sobre el test externo."""
    f = PROC / "metricas_test.json"
    if not f.exists():
        sys.exit(f"Falta {f.name}. Ejecuta antes:  python scripts/evaluar.py\n"
                 f"Sin el, no hay dominio de aplicabilidad medido y una "
                 f"prediccion fuera de dominio no se distingue de una buena.")
    met = json.loads(f.read_text(encoding="utf-8"))
    bandas = []
    for r in met["dominio_aplicabilidad"]:
        lo, hi = LIMITES[r["banda_sim"]]
        rmse = float(r["RMSE"])
        etiqueta, nota = _etiqueta(rmse)
        bandas.append((lo, hi, etiqueta, rmse,
                       f"{nota} Error tipico {rmse:.1f} log."))
    return sorted(bandas, key=lambda b: -b[0])


BANDAS = None         # se rellena en main(), tras comprobar que el fichero existe


def banda(sim):
    for lo, hi, etiqueta, rmse, nota in BANDAS:
        if lo <= sim < hi:
            return etiqueta, rmse, nota
    return BANDAS[0][2], BANDAS[0][3], BANDAS[0][4]


def leer_entrada(args):
    """Devuelve DataFrame con columnas: nombre, smiles_entrada."""
    if args.smiles:
        return pd.DataFrame({"nombre": [f"mol_{i+1}" for i in range(len(args.smiles))],
                             "smiles_entrada": args.smiles})
    f = Path(args.fichero)
    if not f.exists():
        sys.exit(f"No existe el fichero: {f}")
    if f.suffix.lower() == ".csv":
        d = pd.read_csv(f)
        if args.columna not in d.columns:
            sys.exit(f"El CSV no tiene la columna '{args.columna}'. "
                     f"Tiene: {', '.join(d.columns)}")
        nombres = d[args.nombre_col] if args.nombre_col in d.columns else \
            [f"mol_{i+1}" for i in range(len(d))]
        return pd.DataFrame({"nombre": list(nombres), "smiles_entrada": d[args.columna]})
    filas = []
    for i, linea in enumerate(f.read_text(encoding="utf-8").splitlines()):
        linea = linea.strip()
        if not linea or linea.startswith("#"):
            continue
        partes = linea.split(None, 1)
        filas.append({"nombre": partes[1].strip() if len(partes) > 1 else f"mol_{i+1}",
                      "smiles_entrada": partes[0]})
    return pd.DataFrame(filas)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", nargs="*", help="uno o varios SMILES")
    ap.add_argument("--fichero", help="fichero .smi o .csv con las moleculas")
    ap.add_argument("--columna", default="smiles", help="columna de SMILES si es CSV")
    ap.add_argument("--nombre-col", dest="nombre_col", default="nombre")
    ap.add_argument("--salida", help="guardar el resultado en este CSV")
    args = ap.parse_args()
    if not args.smiles and not args.fichero:
        ap.error("hay que dar al menos un SMILES o --fichero")

    global BANDAS
    BANDAS = cargar_bandas()

    d = leer_entrada(args)
    print(f"moleculas de entrada: {len(d)}")

    # ---------------------------------------- estandarizar igual que en el cap. 3
    _frag = rdMolStandardize.LargestFragmentChooser()
    _neu = rdMolStandardize.Uncharger()

    def estandarizar(smi):
        m = Chem.MolFromSmiles(str(smi))
        if m is None:
            return None, None
        try:
            m = rdMolStandardize.Cleanup(m)
            m = _frag.choose(m)
            m = _neu.uncharge(m)
            m = rdMolStandardize.Cleanup(m)
        except Exception:
            return None, None
        return Chem.MolToSmiles(m), m

    est = [estandarizar(s) for s in d.smiles_entrada]
    d["smiles"] = [e[0] for e in est]
    mols = [e[1] for e in est]

    malas = d[d.smiles.isna()]
    if len(malas):
        print(f"\nSMILES que no parsean ({len(malas)}), se omiten:")
        for _, r in malas.iterrows():
            print(f"  {r.nombre}: {r.smiles_entrada}")
    ok = d.smiles.notna().to_numpy()
    d, mols = d[ok].reset_index(drop=True), [m for m, k in zip(mols, ok) if k]
    if not len(d):
        sys.exit("No queda ninguna molecula valida.")

    # ------------------------------------------- features igual que en el cap. 5
    bundle = joblib.load(RAIZ / "modelos" / "modelo_final.joblib")
    mask = np.load(PROC / "bits_activos.npy")
    cols = bundle["columnas_desc"]

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    Xfp = np.array([gen.GetFingerprintAsNumPy(m) for m in mols], dtype=np.uint8)[:, mask]

    desc = pd.DataFrame([Descriptors.CalcMolDescriptors(m) for m in mols])
    faltan = [c for c in cols if c not in desc.columns]
    if faltan:
        print(f"\nAVISO: {len(faltan)} descriptores no los calcula esta version de "
              f"RDKit ({', '.join(faltan[:5])}...). Se rellenan con 0, pero el "
              f"modelo fue entrenado con otra version: reentrenar es lo correcto.")
    desc = desc.reindex(columns=cols).replace([np.inf, -np.inf], np.nan).fillna(0.0)

    X = np.hstack([Xfp, bundle["scaler"].transform(desc.to_numpy(np.float32))]).astype(np.float32)
    d["pIC50_pred"] = bundle["modelo"].predict(X)

    # ------------------------------- similitud al entrenamiento (dominio, cap. 7)
    X_fp_todo = np.load(PROC / "X_fp.npy")
    meta = pd.read_parquet(PROC / "meta.parquet")
    B = X_fp_todo[(meta.particion == "dev").values].astype(np.float32)
    A = Xfp.astype(np.float32)
    inter = A @ B.T
    tan = inter / (A.sum(1)[:, None] + B.sum(1)[None, :] - inter + 1e-9)
    d["similitud_train"] = tan.max(1)

    d[["fiabilidad", "error_tipico", "nota"]] = [banda(s) for s in d.similitud_train]
    d["IC50_nM_aprox"] = 10 ** (9 - d.pIC50_pred)

    d = d.sort_values("pIC50_pred", ascending=False).reset_index(drop=True)

    print("\n" + "=" * 86)
    print(f"{'molecula':<18}{'pIC50':>8}{'IC50 nM':>11}{'sim':>7}  fiabilidad")
    print("=" * 86)
    for _, r in d.iterrows():
        print(f"{str(r.nombre)[:17]:<18}{r.pIC50_pred:>8.2f}{r.IC50_nM_aprox:>11.1f}"
              f"{r.similitud_train:>7.2f}  {r.fiabilidad}")

    fuera = d[d.similitud_train < 0.5]
    if len(fuera):
        print(f"\n{len(fuera)} molecula(s) fuera del dominio de aplicabilidad "
              f"(Tanimoto < 0.5). Su prediccion no deberia usarse para decidir "
              f"una sintesis.")

    # Igual que las bandas: estas cifras se leen de la evaluacion, no se copian.
    met = json.loads((PROC / "metricas_test.json").read_text(encoding="utf-8"))
    tramo_alto = next((r for r in met["regresion_a_la_media"]
                       if r["tramo"] == ">9"), None)
    sesgo = float(tramo_alto["sesgo_medio"]) if tramo_alto else None

    print(f"""
Como leer esto
  - El modelo ORDENA mejor de lo que acierta en valor absoluto (Spearman
    {met['Spearman']:.3f}, RMSE {met['RMSE']:.3f} sobre el test externo). Usalo para
    priorizar, no para estimar la potencia exacta de un candidato.""")
    if sesgo is not None:
        print(f"  - Subestima los compuestos muy potentes: en el tramo pIC50 > 9 el "
              f"sesgo\n    medio es de {sesgo:+.2f} unidades (cap. 7). Una prediccion de "
              f"{9 + sesgo:.1f} puede ser un 9.0 real.")
    print("""  - 'error_tipico' es el RMSE medido en esa franja de similitud sobre el test
    externo, no una estimacion teorica.""")

    if args.salida:
        d.drop(columns=["nota"]).to_csv(args.salida, index=False)
        print(f"\nGuardado: {args.salida}")


if __name__ == "__main__":
    main()

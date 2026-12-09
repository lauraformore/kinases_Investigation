# -*- coding: utf-8 -*-
"""
Descarga las actividades IC50 de una quinasa desde ChEMBL.

Uso (desde la raiz del proyecto):
    python scripts/descargar_chembl.py

Opcional:
    python scripts/descargar_chembl.py --target CHEMBL203 --tipo IC50

Salida:
    datos/crudos/chembl203_ic50_raw.csv

REGLA DE ORO: este script solo ESCRIBE en datos/crudos/.
Nada mas toca ese archivo despues. Toda limpieza genera archivos
nuevos en datos/procesados/.
"""

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

# Servidores de la API REST de ChEMBL, en orden de preferencia.
# El segundo es el espejo de desarrollo del EBI: sirve los mismos datos
# y se usa solo si el de produccion no responde.
HOSTS = [
    "https://www.ebi.ac.uk",
    "https://wwwdev.ebi.ac.uk",
]
RUTA_API = "/chembl/api/data"
PAGE = 1000          # maximo que acepta la API
TIMEOUT = 60
REINTENTOS = 4

# Campos que nos interesan. El resto se descarta al guardar.
COLUMNAS = [
    "molecule_chembl_id",
    "canonical_smiles",
    "standard_type",
    "standard_relation",
    "standard_value",
    "standard_units",
    "pchembl_value",
    "assay_chembl_id",
    "assay_type",
    "assay_description",
    "target_chembl_id",
    "target_organism",
    "data_validity_comment",
    "potential_duplicate",
    "document_chembl_id",
    "bao_label",
]


def pedir(url, params=None, reintentos=REINTENTOS):
    """GET con reintentos y backoff. Devuelve el JSON o lanza RuntimeError."""
    for intento in range(1, reintentos + 1):
        try:
            r = requests.get(url, params=params, timeout=TIMEOUT)
            if r.status_code == 200:
                return r.json()
            print(f"   HTTP {r.status_code}, reintento {intento}/{reintentos}")
        except requests.RequestException as e:
            print(f"   Error de red ({e.__class__.__name__}), "
                  f"reintento {intento}/{reintentos}")
        if intento < reintentos:
            time.sleep(3 * intento)
    raise RuntimeError(f"No se pudo descargar tras {reintentos} intentos: {url}")


def elegir_host(hosts=HOSTS):
    """Devuelve (host, estado) del primer servidor de ChEMBL que responda."""
    for host in hosts:
        print(f"Probando {host} ...")
        try:
            estado = pedir(f"{host}{RUTA_API}/status.json", reintentos=2)
        except RuntimeError:
            print("   no disponible.")
            continue
        print(f"   OK  -  {estado['chembl_db_version']} "
              f"(publicada {estado['chembl_release_date']})")
        return host, estado
    raise RuntimeError(
        "Ningun servidor de ChEMBL responde. Revisa tu conexion o "
        "vuelve a intentarlo mas tarde."
    )


def descargar(host, target, tipo):
    params = {
        "target_chembl_id": target,
        "standard_type": tipo,
        "limit": PAGE,
        "offset": 0,
    }
    filas = []
    print(f"Descargando {tipo} de {target} desde ChEMBL...")

    datos = pedir(f"{host}{RUTA_API}/activity.json", params)
    total = datos["page_meta"]["total_count"]
    print(f"   Registros anunciados por la API: {total}")

    while True:
        filas.extend(datos["activities"])
        print(f"   {len(filas)} / {total}", end="\r", flush=True)

        siguiente = datos["page_meta"].get("next")
        if not siguiente:
            break
        datos = pedir(host + siguiente)

    print(f"\n   Descargados {len(filas)} registros.")
    return filas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="CHEMBL203",
                    help="ChEMBL target ID (def: CHEMBL203 = EGFR)")
    ap.add_argument("--tipo", default="IC50",
                    help="standard_type (def: IC50)")
    args = ap.parse_args()

    raiz = Path(__file__).resolve().parent.parent
    destino = raiz / "datos" / "crudos" / \
        f"{args.target.lower()}_{args.tipo.lower()}_raw.csv"
    destino.parent.mkdir(parents=True, exist_ok=True)

    if destino.exists():
        print(f"AVISO: {destino.name} ya existe. No se sobrescribe.")
        print("Borralo a mano si quieres volver a descargar.")
        sys.exit(0)

    host, estado = elegir_host()
    print()

    filas = descargar(host, args.target, args.tipo)
    if not filas:
        print("No se obtuvo ningun registro. Revisa el target ID.")
        sys.exit(1)

    df = pd.DataFrame(filas)
    presentes = [c for c in COLUMNAS if c in df.columns]
    faltantes = [c for c in COLUMNAS if c not in df.columns]
    if faltantes:
        print(f"   (campos ausentes en la respuesta: {', '.join(faltantes)})")

    df = df[presentes]
    df.to_csv(destino, index=False, encoding="utf-8")

    # Procedencia: sin esto el CSV crudo no es reproducible ni citable.
    procedencia = {
        "archivo": destino.name,
        "descargado_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "servidor": host,
        "chembl_db_version": estado.get("chembl_db_version"),
        "chembl_release_date": estado.get("chembl_release_date"),
        "target_chembl_id": args.target,
        "standard_type": args.tipo,
        "filas": int(len(df)),
        "columnas": list(df.columns),
        "campos_ausentes": faltantes,
    }
    meta = destino.with_suffix(".json")
    meta.write_text(json.dumps(procedencia, indent=2, ensure_ascii=False),
                    encoding="utf-8")

    print()
    print(f"Guardado: {destino}")
    print(f"Procedencia: {meta.name}")
    print(f"   Filas    : {len(df)}")
    print(f"   Columnas : {len(df.columns)}")
    if "molecule_chembl_id" in df.columns:
        print(f"   Moleculas unicas: {df['molecule_chembl_id'].nunique()}")
    print()
    print("Trazabilidad para el capitulo 03:")
    print(f"   paso 0 (crudo ChEMBL)  ->  {len(df)} registros")
    print()
    print("Siguiente paso: abrir capitulos/03_datos.md / 04_eda.ipynb")


if __name__ == "__main__":
    main()

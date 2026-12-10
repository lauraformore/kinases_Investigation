# -*- coding: utf-8 -*-
"""
Reconstruye el proyecto entero, en orden, desde los datos crudos.

El pipeline son once pasos y cada uno consume lo que produce el anterior. Tenerlo
escrito solo en el README es fragil: el orden se desactualiza, los argumentos se
copian mal y un paso que falla pasa desapercibido porque el siguiente reutiliza
el fichero viejo que seguia en disco. Eso ya paso una vez en este proyecto.

Uso:
    python scripts/reconstruir.py                 # todo menos la descarga
    python scripts/reconstruir.py --con-descarga  # incluye ChEMBL (necesita red)
    python scripts/reconstruir.py --desde representar
    python scripts/reconstruir.py --lista

Si un paso falla, el script PARA. No sigue con datos a medias.
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
PROC = RAIZ / "datos" / "procesados"

MODELOS = ["0_baseline_media", "1_ridge", "2_random_forest",
           "3_hist_gradient_boosting", "4_xgboost", "5_lightgbm"]

# (nombre, [comandos], en_la_pasada_por_defecto)
PASOS = [
    ("descargar",  [["descargar_chembl.py"]], False),
    ("limpiar",    [["limpiar_datos.py"]], True),
    ("split",      [["hacer_split.py"]], True),
    ("representar", [["representar.py"]], True),
    ("modelar",    [["modelar.py", "--modelo", m, "--esquema", e]
                    for m in MODELOS for e in ("scaffold", "aleatorio")], True),
    ("oof",        [["oof.py"]], True),
    ("buscar_hp",  [["buscar_hp.py", "--inicio", "0", "--n", "28",
                     "--folds", "0", "1", "2"]], True),
    ("confirmar_hp", "ESPECIAL", True),
    ("final",      [["resumen_y_final.py"]], True),
    ("evaluar",    [["evaluar.py"]], True),
    ("interpretar", [["interpretar.py"]], True),
    ("validacion_fda", [["validacion_fda.py"]], False),
]

# Ficheros que quedan obsoletos en cuanto cambia la particion. Los scripts que
# los escriben ACUMULAN filas, asi que si no se borran se mezclan resultados de
# dos particiones distintas en el mismo CSV sin que nada avise.
A_BORRAR = {
    "modelar": ["resultados_cv.csv"],
    "buscar_hp": ["busqueda_hp.csv"],
}

N_FINALISTAS = 3          # cuantas configuraciones de la criba se confirman con 5 folds


def ejecutar(argumentos):
    cmd = [sys.executable, str(RAIZ / "scripts" / argumentos[0]), *argumentos[1:]]
    print(f"\n$ python scripts/{' '.join(argumentos)}", flush=True)
    t0 = time.time()
    r = subprocess.run(cmd, cwd=RAIZ)
    if r.returncode != 0:
        sys.exit(f"\nFALLO en scripts/{argumentos[0]} (codigo {r.returncode}). "
                 f"Se para aqui: seguir dejaria el proyecto con datos de dos "
                 f"ejecuciones distintas mezclados.")
    print(f"  ({time.time()-t0:.0f}s)", flush=True)


def confirmar_hp():
    """Reejecuta con los 5 folds las mejores configuraciones de la criba.

    La criba usa 3 folds porque es casi el doble de rapida, pero 3 folds dan una
    estimacion mas ruidosa. Confirmar solo la primera seria quedarse con quien
    tuvo suerte en la criba; se confirman las N_FINALISTAS mejores y luego
    resumen_y_final.py elige entre las confirmadas.
    """
    import pandas as pd
    d = pd.read_csv(PROC / "busqueda_hp.csv")
    criba = d[d.n_folds == 3].nsmallest(N_FINALISTAS, "RMSE")
    print(f"\nFinalistas de la criba: {list(criba.cfg)}")
    for cfg in criba.cfg:
        ejecutar(["buscar_hp.py", "--inicio", str(int(cfg)), "--n", "1",
                  "--folds", "0", "1", "2", "3", "4"])


def main():
    nombres = [n for n, _, _ in PASOS]
    ap = argparse.ArgumentParser()
    ap.add_argument("--desde", choices=nombres, help="empezar en este paso")
    ap.add_argument("--hasta", choices=nombres, help="parar tras este paso")
    ap.add_argument("--con-descarga", action="store_true",
                    help="incluir descargar_chembl.py (necesita red)")
    ap.add_argument("--con-fda", action="store_true",
                    help="incluir validacion_fda.py (necesita red)")
    ap.add_argument("--lista", action="store_true", help="solo listar los pasos")
    args = ap.parse_args()

    if args.lista:
        for n, _, por_defecto in PASOS:
            print(f"  {n:<16} {'' if por_defecto else '(solo con su opcion: necesita red)'}")
        return

    i0 = nombres.index(args.desde) if args.desde else 0
    i1 = nombres.index(args.hasta) if args.hasta else len(PASOS) - 1

    plan = []
    for i, (nombre, cmds, por_defecto) in enumerate(PASOS):
        if not (i0 <= i <= i1):
            continue
        if nombre == "descargar" and not args.con_descarga:
            continue
        if nombre == "validacion_fda" and not args.con_fda:
            continue
        plan.append((nombre, cmds))

    print("Pasos a ejecutar: " + " -> ".join(n for n, _ in plan))
    t0 = time.time()

    for nombre, cmds in plan:
        print(f"\n{'='*66}\n== {nombre}\n{'='*66}")
        for f in A_BORRAR.get(nombre, []):
            ruta = PROC / f
            if ruta.exists():
                ruta.unlink()
                print(f"  borrado {f} (acumula filas; mezclarlo con la particion "
                      f"nueva daria resultados inconsistentes)")
        if cmds == "ESPECIAL":
            confirmar_hp()
        else:
            for c in cmds:
                ejecutar(c)

    print(f"\n{'='*66}")
    print(f"Reconstruccion completa en {(time.time()-t0)/60:.1f} min.")
    print("Siguiente: jupyter-book build .")


if __name__ == "__main__":
    main()

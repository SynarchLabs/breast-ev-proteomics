"""Reproducción a partir de los CSV incluidos en el repositorio."""
from pathlib import Path
import hashlib
import os
import argparse
import re
import sys
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent


def verify():
    rows = (ROOT/"checksums.sha256").read_text().splitlines()
    if not rows:
        raise ValueError("Manifiesto vacío")
    for line in rows:
        digest, name = line.split("  ",1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Archivo distinto de la versión documentada: {name}")
    print(f"Integridad verificada en {len(rows)} archivos.",flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--refit",action="store_true",help="Volver a entrenar los bosques aleatorios")
    cli.add_argument("--name",default="current",help="Subdirectorio dentro de runs")
    cli.add_argument("--verify-only",action="store_true",help="Comprobar integridad y terminar")
    args = cli.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*",args.name):
        cli.error("Nombre de ejecución no válido")
    verify()
    if args.verify_only:
        return
    dest = ROOT/"runs"/args.name
    tables = dest/"tables"
    tables.mkdir(parents=True,exist_ok=True)
    env = dict(os.environ,EV_OUT=str(dest))

    def stage(script):
        print("\n"+script,flush=True)
        subprocess.run([sys.executable,str(ROOT/"scripts"/script)],env=env,cwd=ROOT,check=True)

    stage("01_test_murine_differential_abundance.py")
    stage("02_map_mouse_to_human_proteins.py")
    if args.refit:
        stage("03_train_random_forests.py")
    else:
        print("\n03 · Recuperando predicciones, selección por pliegue y consenso.",flush=True)
        for name in ["03_consensus.csv","03_folds.csv","03_oof.csv"]:
            shutil.copyfile(ROOT/"results/tables"/name,tables/name)
    for name in [
        "04_evaluate_classifier_performance.py",
        "05_audit_xu_detection_patterns.py",
        "06_compare_cfl2_across_cohorts.py",
        "07_plot_discovery_and_audits.py",
    ]:
        stage(name)
    print(f"Resultados en runs/{args.name}/")


if __name__=="__main__":
    main()

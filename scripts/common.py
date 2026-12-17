"""Rutas portables y contratos compartidos. Ninguna lectura al importar."""
import os
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/input"
REF = ROOT / "data/reference"
OUT = Path(os.environ.get("EV_OUT", ROOT / "runs/current")).resolve()
TABLES = OUT / "tables"
FIG = OUT / "figures"
SEEDS = (42, 142, 242)
GROUPS = ["control", "tumor", "metastasis", "kidney_met", "lung_met"]
PANEL_A = ["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2"]
PANEL_B = {"RPS10": "P46783", "H1-5": "P16401", "C8A": "P07357",
           "CD9": "P21926", "B2M": "P61769"}
RULES = ["strict", "intermediate", "fdr", "shen", "all"]
LABELS = ["LumA", "LumB", "HER2", "TNBC"]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return pd.read_csv(path, float_precision="round_trip", low_memory=False)


def write(df, name):
    TABLES.mkdir(parents=True, exist_ok=True)
    df.to_csv(TABLES / (name + ".csv"), index=False, lineterminator="\n")

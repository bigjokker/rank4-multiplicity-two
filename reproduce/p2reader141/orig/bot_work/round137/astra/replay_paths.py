"""A fresh output directory can hold a replay while the original evidence stays intact."""
from pathlib import Path
import os

HERE = Path(__file__).resolve().parent


def output(name):
    folder = Path(os.environ.get("LATTICE_R137_OUTPUT", HERE))
    folder.mkdir(parents=True, exist_ok=True)
    return folder / name

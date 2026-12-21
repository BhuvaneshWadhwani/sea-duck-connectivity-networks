"""Loading the original data exactly as the R script does."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

from . import DATA_RAW

RAW_FILE = DATA_RAW / "duck_nodes.csv"
ZENODO_MD5 = "f2d73d2665deeecabad81c77fd251018"  # doi:10.5281/zenodo.10137096

WEIGHT_COLUMNS = [
    "wt_sp", "wt_dur", "wt_ind", "wt_indsp", "wt_cap",
    "wt_ew", "wt_spew", "wt_indspew", "wt_spewcap",
]


def md5(path: Path = RAW_FILE) -> str:
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def load_movements(path: Path = RAW_FILE) -> pd.DataFrame:
    """Read ``duck_nodes.csv`` the way ``read.csv`` + ``na.omit`` does in R.

    R's ``read.csv`` keeps empty strings in character columns (only the literal
    ``"NA"`` becomes missing). The two incomplete columns (``site``, ``age``) use
    empty strings, so ``na.omit(all_res)`` drops no rows. We reproduce that by
    disabling pandas' default NA parsing and treating only ``"NA"`` as missing.
    """
    df = pd.read_csv(path, keep_default_na=False, na_values=["NA"])
    n_before = len(df)
    df = df.dropna()  # == na.omit(all_res); a no-op on the published file
    df.attrs["rows_dropped_by_na_omit"] = n_before - len(df)
    df["spew"] = df["species"] + "." + df["ew"]  # all_res$spew in R
    df["bird"] = df["id"].str.replace(r"_\d+$", "", regex=True)
    return df

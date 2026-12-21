"""Sensitivity of node importance to the weighting scheme (R lines 616-744;
paper Appendix S1: Figure S2)."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from . import metrics
from .network import edge_table, node_table

# scheme code -> weight column, exactly as in the R script.
# NB: the R "spew" block sums wt_ew, not wt_spew (REPLICATION_NOTES A2), so it
# duplicates "ew". The corrected variant is offered separately as an extension.
SCHEMES_R = {
    "spew": "wt_ew",
    "sp": "wt_sp",
    "ind": "wt_ind",
    "ew": "wt_ew",
    "cap": "wt_cap",
    "indsp": "wt_indsp",
    "indspew": "wt_indspew",
    "dur": "wt_dur",
}
SCHEME_LABELS = {
    "spew": "Sp + Region", "sp": "Species", "ind": "Individual", "ew": "Region",
    "cap": "Capture site", "indsp": "Ind + Sp", "indspew": "Ind + Sp + Reg", "dur": "Duration",
    "spew_true": "Sp + Region (wt_spew)",
}
METRICS = ["indegree", "outdegree", "betweenness", "dPC"]


def scheme_metrics(df: pd.DataFrame, weight: str, alpha: float = 0.5) -> pd.DataFrame:
    """In/out degree, betweenness and dPC under one weighting. Conefor links are
    scaled by the maximum weight here (``links$weight/max(links$weight)``)."""
    nodes = node_table(df, weight)
    edges = edge_table(df, weight)
    ids = list(nodes.index)
    out = pd.DataFrame(index=pd.Index(ids, name="node"))
    out["indegree"] = metrics.degree_w(edges, ids, "in", alpha)["alpha"]
    out["outdegree"] = metrics.degree_w(edges, ids, "out", alpha)["alpha"]
    out["betweenness"] = metrics.betweenness_w(edges, ids, alpha)
    out["dPC"] = metrics.conefor_pc(nodes["weight"], edges, norm="max")["dPC"]
    out["node_weight"] = nodes["weight"]
    return out


def run_all(df: pd.DataFrame, schemes: dict | None = None) -> pd.DataFrame:
    """Long table: node, scheme, metric, value."""
    schemes = schemes or SCHEMES_R
    frames = []
    for code, col in schemes.items():
        m = scheme_metrics(df, col)
        long = m[METRICS].reset_index().melt(id_vars="node", var_name="metric", value_name="value")
        long["scheme"] = code
        frames.append(long)
    return pd.concat(frames, ignore_index=True)


def mixed_models(long: pd.DataFrame) -> pd.DataFrame:
    """``lmer(value ~ type + (1|node))`` per metric (REML, reference level = first
    scheme alphabetically, as R's factor default)."""
    rows = []
    for metric, d in long.groupby("metric"):
        ref = sorted(d["scheme"].unique())[0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = smf.mixedlm(f"value ~ C(scheme, Treatment('{ref}'))", d, groups=d["node"]).fit(reml=True)
        for term in fit.fe_params.index:
            name = "(Intercept: " + ref + ")" if term == "Intercept" else term.split("T.")[-1].rstrip("]")
            rows.append({"metric": metric, "term": name, "estimate": fit.fe_params[term],
                         "SE": fit.bse_fe[term], "p": fit.pvalues[term]})
    return pd.DataFrame(rows)


def rank_cv(long: pd.DataFrame) -> pd.DataFrame:
    """Coefficient of variation of each node's rank across weighting schemes.

    Ranks are computed within (metric, scheme), 1 = most important, ties averaged;
    CV = SD / mean of a node's ranks over schemes (sample SD). The paper reports
    mean 0.27, range 0.00-1.64 without specifying the ranking details.
    """
    r = long.copy()
    r["rank"] = r.groupby(["metric", "scheme"])["value"].rank(ascending=False, method="average")
    cv = r.groupby(["metric", "node"])["rank"].agg(lambda x: x.std(ddof=1) / x.mean())
    return cv.rename("cv_rank").reset_index()


def rank_concordance(long: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation of node values between every scheme and the main
    (region) weighting, per metric (extension)."""
    w = long.pivot_table(index=["metric", "node"], columns="scheme", values="value")
    out = {}
    for metric, d in w.groupby(level="metric"):
        out[metric] = d.corr(method="spearman")["ew"]
    return pd.DataFrame(out)

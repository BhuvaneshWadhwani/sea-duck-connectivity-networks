"""Node importance metrics.

* ``degree_w`` and ``betweenness_w`` re-implement the R package **tnet**
  (Opsahl, Agneessens & Skvoretz 2010), which the original script calls with
  ``alpha = 0.5``.
* ``conefor_pc`` re-implements the **Conefor 2.6** probability-of-connectivity
  index (Saura & Pascual-Hortal 2007; Saura & Rubio 2010) that the authors ran
  as an external GUI program (partial linkage, probabilities, PC, deltas).
"""

from __future__ import annotations

import igraph as ig
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def _tnet_edges(edges: pd.DataFrame) -> pd.DataFrame:
    """``as.tnet``: weighted one-mode edge list (i, j, w) with self-loops removed.

    Ties of zero strength (possible only under the duration weighting, where a
    0-day residency gets weight 0) are dropped: they carry no flow, and would
    otherwise give an infinite tnet distance 1/w^alpha.
    """
    e = edges[["from", "to", "weight"]].copy()
    return e[(e["from"] != e["to"]) & (e["weight"] > 0)]


def degree_w(edges: pd.DataFrame, nodes, direction: str = "out", alpha: float = 0.5) -> pd.DataFrame:
    """``tnet::degree_w(net, measure=c("degree","output","alpha"), type=..., alpha)``.

    degree = number of out- (in-) neighbours, output = strength (summed weight),
    alpha  = degree^(1-alpha) * strength^alpha (Opsahl et al. 2010).
    Nodes without edges get 0, as tnet returns rows 1..max(id) (and the R script
    appends a zero row for node 88 in the black scoter network).
    """
    e = _tnet_edges(edges)
    col = "from" if direction == "out" else "to"
    k = e.groupby(col).size().reindex(nodes, fill_value=0).astype(float)
    s = e.groupby(col)["weight"].sum().reindex(nodes, fill_value=0.0)
    return pd.DataFrame({"degree": k, "output": s, "alpha": k ** (1 - alpha) * s ** alpha},
                        index=pd.Index(nodes, name="node"))


def betweenness_w(edges: pd.DataFrame, nodes, alpha: float = 0.5, directed: bool | None = None) -> pd.Series:
    """``tnet::betweenness_w(net, alpha)``.

    Tie strengths are converted to distances 1 / w^alpha (tnet additionally
    divides by the mean weight, a constant that cannot change shortest paths)
    and igraph's Brandes betweenness is computed on the weighted graph. If
    ``directed`` is None it is detected as in tnet: the network is directed when
    the edge list is not symmetric.
    """
    e = _tnet_edges(edges)
    if directed is None:
        fwd = {(a, b): w for a, b, w in e[["from", "to", "weight"]].itertuples(index=False)}
        directed = any(fwd.get((b, a)) != w for (a, b), w in fwd.items())
    ids = list(nodes)
    pos = {v: i for i, v in enumerate(ids)}
    g = ig.Graph(n=len(ids), edges=[(pos[a], pos[b]) for a, b in zip(e["from"], e["to"])],
                 directed=True)
    dist = (1.0 / e["weight"].to_numpy()) ** alpha
    b = g.betweenness(weights=dist, directed=directed)
    return pd.Series(b, index=pd.Index(ids, name="node"), name="betweenness")


# --------------------------------------------------------------------------- Conefor PC
def probability_matrix(edges: pd.DataFrame, nodes, norm: str = "sum", combine: str = "max") -> np.ndarray:
    """Symmetric direct-dispersal probability matrix from the Conefor link file.

    ``norm='sum'``  -> p_ij = w_ij / sum(w)  (main networks, R lines 577-594)
    ``norm='max'``  -> p_ij = w_ij / max(w)  (sensitivity networks, R lines 626-696)
    Both directions of a pair appear in the link file; ``combine`` decides how a
    symmetric value is formed (see REPLICATION_NOTES A4). Self-loops are ignored
    because p_ii = 1 by definition of PC.
    """
    e = edges[["from", "to", "weight"]].copy()
    denom = e["weight"].sum() if norm == "sum" else e["weight"].max()
    e = e[e["from"] != e["to"]]
    pos = {v: i for i, v in enumerate(nodes)}
    n = len(pos)
    P = np.zeros((n, n))
    for a, b, w in e.itertuples(index=False):
        i, j, p = pos[a], pos[b], w / denom
        if combine == "max":
            P[i, j] = P[j, i] = max(P[i, j], p)
        elif combine == "sum":
            P[i, j] += p
            P[j, i] += p
        else:
            raise ValueError(combine)
    return np.clip(P, 0, 1)


def _max_product_paths(P: np.ndarray) -> np.ndarray:
    """p*_ij: maximum product probability over all paths (Dijkstra on -log p)."""
    with np.errstate(divide="ignore"):
        W = np.where(P > 0, -np.log(P), 0.0)
    # scipy treats explicit zeros as missing edges; a p = 1 link (-log = 0) is
    # represented by a tiny positive distance so it is not dropped.
    W[(P >= 1.0)] = 1e-12
    D = dijkstra(csr_matrix(W), directed=False)
    S = np.exp(-D)
    np.fill_diagonal(S, 1.0)
    return S


def pc_numerator(a: np.ndarray, P: np.ndarray) -> float:
    """sum_i sum_j a_i a_j p*_ij (PC up to the constant 1/A_L^2, which cancels in dPC)."""
    return float(a @ _max_product_paths(P) @ a)


def conefor_pc(nodes_attr: pd.Series, edges: pd.DataFrame, norm: str = "sum",
               combine: str = "max") -> pd.DataFrame:
    """Node importance dPC = 100 (PC - PC_remove_k) / PC with its three fractions
    (Saura & Rubio 2010): dPCintra, dPCflux, dPCconnector."""
    ids = list(nodes_attr.index)
    a = nodes_attr.to_numpy(float)
    P = probability_matrix(edges, ids, norm=norm, combine=combine)
    S = _max_product_paths(P)
    PC = float(a @ S @ a)
    rows = []
    for k in range(len(ids)):
        keep = np.arange(len(ids)) != k
        PCk = pc_numerator(a[keep], P[np.ix_(keep, keep)])
        dpc = 100 * (PC - PCk) / PC
        intra = 100 * a[k] ** 2 / PC
        flux = 100 * 2 * (a[k] * (S[k] @ a) - a[k] ** 2) / PC
        rows.append((dpc, intra, flux, dpc - intra - flux))
    out = pd.DataFrame(rows, columns=["dPC", "dPCintra", "dPCflux", "dPCconnector"],
                       index=pd.Index(ids, name="node"))
    out.attrs["PC_numerator"] = PC
    return out


# --------------------------------------------------------------------------- bundle
def centrality_table(edges: pd.DataFrame, node_weight: pd.Series, nodes, alpha: float = 0.5,
                     norm: str = "sum") -> pd.DataFrame:
    """The four metrics of the paper for one network, for every node in ``nodes``."""
    out = pd.DataFrame(index=pd.Index(nodes, name="node"))
    out["indegree"] = degree_w(edges, nodes, "in", alpha)["alpha"]
    out["outdegree"] = degree_w(edges, nodes, "out", alpha)["alpha"]
    out["betweenness"] = betweenness_w(edges, nodes, alpha)
    out["dPC"] = conefor_pc(node_weight.reindex(nodes, fill_value=0.0), edges, norm=norm)["dPC"]
    return out

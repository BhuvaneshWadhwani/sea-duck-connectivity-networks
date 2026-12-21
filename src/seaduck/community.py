"""Community detection ensembles.

The original study is internally inconsistent about the algorithm (see
REPLICATION_NOTES, A1): the text names label propagation evaluated by
Girvan-Newman modularity, the R code calls ``cluster_leiden`` (default
objective CPM, resolution 1) for the multispecies and white-winged scoter
networks and ``cluster_louvain`` for black and surf scoters. All are randomised
and the script sets no seed. We therefore run each algorithm many times on the
undirected, weight-summed projection used in R and keep every partition.
"""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass, field

import igraph as ig
import numpy as np
import pandas as pd

METHODS = {
    # literal R call: cluster_leiden(as.undirected(net)) with igraph defaults
    "leiden_cpm": lambda u: u.community_leiden(objective_function="CPM", weights="weight",
                                               resolution=1.0, beta=0.01, n_iterations=2),
    # literal R call: cluster_louvain(as.undirected(net))
    "louvain": lambda u: u.community_multilevel(weights="weight"),
    # method named in the paper text: label propagation (igraph cluster_label_prop)
    "label_propagation": lambda u: u.community_label_propagation(weights="weight"),
    # reference: Leiden optimising modularity directly
    "leiden_modularity": lambda u: u.community_leiden(objective_function="modularity",
                                                      weights="weight", n_iterations=-1),
}

METHOD_LABELS = {
    "leiden_cpm": "Leiden, CPM γ=1 (R default; literal code)",
    "louvain": "Louvain (literal code, BLSC/SUSC)",
    "label_propagation": "Label propagation (paper text)",
    "leiden_modularity": "Leiden, modularity objective (reference)",
}


def canonical(membership, lon) -> tuple:
    """Relabel modules 1..k ordered west -> east by mean node longitude, so the
    same partition always gets the same labels (and colours)."""
    m = np.asarray(membership)
    lon = np.asarray(lon)
    order = sorted(set(m), key=lambda c: lon[m == c].mean())
    remap = {c: i + 1 for i, c in enumerate(order)}
    return tuple(remap[c] for c in m)


@dataclass
class Ensemble:
    method: str
    partitions: list = field(default_factory=list)   # canonical tuples
    modularity: list = field(default_factory=list)

    @property
    def n_modules(self):
        return [len(set(p)) for p in self.partitions]

    def best(self) -> tuple:
        """Partition with the highest Girvan-Newman modularity over all runs."""
        return self.partitions[int(np.argmax(self.modularity))]

    def modal(self) -> tuple:
        return Counter(self.partitions).most_common(1)[0][0]

    def summary(self) -> dict:
        q = np.array(self.modularity)
        k = np.array(self.n_modules)
        c = Counter(self.partitions)
        return {
            "method": METHOD_LABELS.get(self.method, self.method),
            "runs": len(q),
            "distinct partitions": len(c),
            "modal k": Counter(k.tolist()).most_common(1)[0][0],
            "k range": f"{k.min()}–{k.max()}",
            "Q median": np.median(q),
            "Q max": q.max(),
            "k at Q max": len(set(self.best())),
            "share of runs = best partition": c[self.best()] / len(q),
        }


def run_ensemble(u: ig.Graph, method: str, n_runs: int = 1000, seed: int = 2024) -> Ensemble:
    """Run ``method`` ``n_runs`` times on the undirected graph ``u``.

    python-igraph draws random numbers from Python's ``random`` module, so
    seeding it makes every run reproducible.
    """
    ens = Ensemble(method)
    lon = u.vs["lon"]
    for r in range(n_runs):
        random.seed(seed + r)
        cl = METHODS[method](u)
        ens.partitions.append(canonical(cl.membership, lon))
        ens.modularity.append(u.modularity(cl.membership, weights="weight"))
    return ens


def coassignment(ens: Ensemble) -> np.ndarray:
    """Fraction of runs in which each pair of nodes falls in the same module."""
    P = np.array(ens.partitions)
    n = P.shape[1]
    C = np.zeros((n, n))
    for row in P:
        C += row[:, None] == row[None, :]
    return C / len(P)


def partition_series(u: ig.Graph, membership) -> pd.Series:
    return pd.Series(membership, index=pd.Index(u.vs["node"], name="node"), name="module")


def module_boundary_longitude(u: ig.Graph, membership) -> pd.DataFrame:
    """Longitudinal extent of each module (used to locate east-west boundaries)."""
    df = pd.DataFrame({"module": membership, "lon": u.vs["lon"], "lat": u.vs["lat"]})
    return df.groupby("module")["lon"].agg(["min", "max", "count"])


def rewired_modularity(u: ig.Graph, n: int = 200, seed: int = 7, method: str = "louvain") -> np.ndarray:
    """Null distribution of the best modularity achievable on degree-preserving
    rewirings of ``u`` with edge weights shuffled across edges (extension)."""
    rng = random.Random(seed)
    out = []
    w = list(u.es["weight"])
    for r in range(n):
        random.seed(seed * 1000 + r)
        g = u.copy()
        g.rewire(n=10 * g.ecount(), mode="simple")
        ww = w[:]
        rng.shuffle(ww)
        g.es["weight"] = ww
        cl = METHODS[method](g)
        out.append(g.modularity(cl.membership, weights="weight"))
    return np.array(out)


# --------------------------------------------------------------------------- agreement
def _contingency(a, b) -> np.ndarray:
    return pd.crosstab(pd.Series(list(a)), pd.Series(list(b))).to_numpy()


def adjusted_rand(a, b) -> float:
    """Adjusted Rand index between two labelings (Hubert & Arabie 1985)."""
    from scipy.special import comb
    C = _contingency(a, b)
    n = C.sum()
    s_ij = comb(C, 2).sum()
    s_a = comb(C.sum(1), 2).sum()
    s_b = comb(C.sum(0), 2).sum()
    expected = s_a * s_b / comb(n, 2)
    return float((s_ij - expected) / (0.5 * (s_a + s_b) - expected))


def nmi(a, b) -> float:
    """Normalised mutual information (arithmetic-mean normalisation)."""
    C = _contingency(a, b).astype(float)
    P = C / C.sum()
    pa, pb = P.sum(1), P.sum(0)
    nz = P > 0
    mi = (P[nz] * np.log(P[nz] / np.outer(pa, pb)[nz])).sum()
    h = lambda p: -(p[p > 0] * np.log(p[p > 0])).sum()
    return float(2 * mi / (h(pa) + h(pb)))

"""Node/edge tables and igraph networks, mirroring the R ``ddply`` + igraph code.

Conventions
-----------
* Node ids are the integer cluster ids 1..88 from the ``to``/``from`` columns.
* Every graph carries all vertices it needs, with the vertex attribute ``node``
  holding the original id, so results can always be joined back by id.
"""

from __future__ import annotations

import igraph as ig
import numpy as np
import pandas as pd


# --------------------------------------------------------------------------- tables
def node_table(df: pd.DataFrame, weight: str = "wt_ew") -> pd.DataFrame:
    """``ddply(all_res, .(to), weight=sum(w), lon=mean(lon), lat=mean(lat))``."""
    out = (
        df.groupby("to")
        .agg(weight=(weight, "sum"), lon=("lon", "mean"), lat=("lat", "mean"),
             n_centroids=("to", "size"))
        .rename_axis("node")
    )
    return out


def edge_table(df: pd.DataFrame, weight: str = "wt_ew", by: list[str] | None = None,
               drop_loops: bool = False) -> pd.DataFrame:
    """``ddply(all_res, .(from, to[, by]), weight=sum(w))`` (+ ``na.omit``, a no-op)."""
    keys = ["from", "to"] + (by or [])
    e = df.groupby(keys)[weight].sum().reset_index(name="weight")
    e["n_moves"] = df.groupby(keys).size().values
    if drop_loops:
        e = e[e["from"] != e["to"]]
    return e.reset_index(drop=True)


def composition(df: pd.DataFrame, by: str | list[str], weight: str = "wt_ew",
                nodes: pd.Index | None = None) -> pd.DataFrame:
    """Node x category table of summed weights (the reshaped ``nodes_sp``,
    ``nodes_sea``, ``nodes_ew`` ... tables used for pie charts). Missing = 0."""
    t = df.pivot_table(index="to", columns=by, values=weight, aggfunc="sum", fill_value=0.0)
    t = t.rename_axis("node")
    if nodes is not None:
        t = t.reindex(nodes, fill_value=0.0)
    return t


# --------------------------------------------------------------------------- graphs
def build_graph(nodes: pd.DataFrame, edges: pd.DataFrame, drop_loops: bool = True,
                edge_attrs: list[str] | None = None) -> ig.Graph:
    """``graph_from_data_frame(d=links, vertices=nodes, directed=TRUE)`` followed by
    ``simplify(remove.multiple=FALSE, remove.loops=TRUE)``."""
    e = edges[edges["from"] != edges["to"]] if drop_loops else edges
    ids = list(nodes.index)
    pos = {v: i for i, v in enumerate(ids)}
    attrs = {"weight": e["weight"].astype(float).tolist()}
    for a in edge_attrs or []:
        attrs[a] = e[a].tolist()
    if "n_moves" in e:
        attrs["n_moves"] = e["n_moves"].tolist()
    g = ig.Graph(
        n=len(ids),
        edges=[(pos[a], pos[b]) for a, b in zip(e["from"], e["to"])],
        directed=True,
        edge_attrs=attrs,
    )
    g.vs["node"] = ids
    g.vs["name"] = [str(i) for i in ids]
    for col in nodes.columns:
        g.vs[col] = nodes[col].tolist()
    return g


def drop_isolates(g: ig.Graph) -> ig.Graph:
    """``Isolated = which(degree(net)==0); delete.vertices(net, Isolated)``."""
    keep = [v.index for v in g.vs if g.degree(v.index) > 0]
    return g.induced_subgraph(keep)


def species_graph(df: pd.DataFrame, species: str, nodes: pd.DataFrame,
                  weight: str = "wt_ew") -> ig.Graph:
    """Single-species network as built in R.

    ``net_sp`` holds one edge per (from, to, species); the R code deletes the
    other species' edges and then the vertices left isolated. The node attribute
    ``weight`` is the species-specific node weight (``weight.<SP>`` in R).
    """
    e = edge_table(df, weight, by=["species"])
    e = e[e["species"] == species]
    sp_w = composition(df, "species", weight, nodes.index)[species]
    nd = nodes.copy()
    nd["weight"] = sp_w
    g = build_graph(nd, e, drop_loops=True)
    return drop_isolates(g)


SEASON_EDGE_TYPES = {
    "W": "Winter (within-winter moves)",
    "SM": "Spring migration",
    "B": "Breeding (within-breeding moves)",
    "WM": "Fall / molt migration",
}


def seasonal_graph(df: pd.DataFrame, type2: str, nodes: pd.DataFrame,
                   weight: str = "wt_ew") -> ig.Graph:
    """Seasonal sub-network (``net.w``, ``net.b``, ``net.sm``, ``net.wm`` in R).

    Edges are restricted to one ``type2`` class. As in R, isolated vertices are
    removed for the winter and breeding networks but kept for the two migration
    networks (this only affects drawing, not any metric).
    """
    e = edge_table(df, weight, by=["type2"])
    e = e[e["type2"] == type2]
    g = build_graph(nodes, e, drop_loops=True)
    return drop_isolates(g) if type2 in ("W", "B") else g


# --------------------------------------------------------------------------- helpers
def to_frame(g: ig.Graph) -> pd.DataFrame:
    """Directed edge list of an igraph network in original node ids."""
    node = np.asarray(g.vs["node"])
    src, dst = np.array(g.get_edgelist()).T if g.ecount() else (np.array([], int),) * 2
    return pd.DataFrame({"from": node[src], "to": node[dst], "weight": g.es["weight"]})


def undirected(g: ig.Graph) -> ig.Graph:
    """``as.undirected(net)`` with R igraph defaults: ``mode="collapse"`` and
    ``edge.attr.comb`` summing weights."""
    u = g.copy()
    u.to_undirected(mode="collapse", combine_edges={"weight": "sum", "n_moves": "sum"})
    return u

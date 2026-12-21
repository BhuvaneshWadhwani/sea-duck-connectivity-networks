"""Export the replication's real data to docs/presentation/data.js for the slide deck.

Run from the repository root (after the notebook has written data/processed/):

    .venv/Scripts/python docs/presentation/build/make_data.py

Everything the deck draws comes from here: the 3,611 residency centroids of
duck_nodes.csv, the 88 nodes and 1,251 directed edges, the species networks,
centralities, modules, the robustness curves and the basemap (Natural Earth
1:50m, EPSG:5070 as in the R script). Coordinates are written in projected
kilometres (x east, y north). The file is plain JS (window.DATA = ...), so the
deck also works when opened from file:// without a server.
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import box
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from seaduck import DATA_PROCESSED, SPECIES, data, geo, metrics as mt, network as nw  # noqa: E402

OUT = ROOT / "docs" / "presentation" / "data.js"
SEED = 2024
TOL = 4000          # simplification tolerance (m) for the basemap
KM = 1000.0

# map window (projected metres): the study extent of the R script, a bit trimmed
X0, X1, Y0, Y1 = -4_400_000, 3_300_000, 300_000, 5_900_000
WINDOW = box(X0, Y0, X1, Y1)


def r1(v):
    return [round(float(a) / KM, 1) for a in v]


def lines_of(geom) -> list[list[float]]:
    """Flat [x0, y0, x1, y1, ...] km lists for every line part of a geometry."""
    out = []
    if geom.is_empty:
        return out
    if geom.geom_type in ("Polygon", "MultiPolygon"):
        polys = getattr(geom, "geoms", [geom])
        for p in polys:
            for ring in [p.exterior, *p.interiors]:
                out.append(ring)
        parts = out
        out = []
    else:
        parts = getattr(geom, "geoms", [geom])
    for p in parts:
        if p.geom_type in ("LineString", "LinearRing") and len(p.coords) > 1:
            xy = np.asarray(p.coords)
            flat = np.column_stack([np.round(xy[:, 0] / KM, 1), np.round(xy[:, 1] / KM, 1)]).ravel()
            out.append(flat.tolist())
        elif p.geom_type.startswith("Multi") or p.geom_type == "GeometryCollection":
            out.extend(lines_of(p))
    return out


def polys_of(geom) -> list[list[list[float]]]:
    """Polygons as lists of rings (flat km lists), for even-odd filling."""
    out = []
    for p in getattr(geom, "geoms", [geom]):
        if p.geom_type != "Polygon" or p.is_empty:
            continue
        rings = [p.exterior, *p.interiors]
        out.append([np.column_stack([np.round(np.asarray(r.coords)[:, 0] / KM, 1),
                                     np.round(np.asarray(r.coords)[:, 1] / KM, 1)]).ravel().tolist() for r in rings])
    return out


def basemap_layers() -> dict:
    bm = geo.basemap()
    # the deck's camera sees beyond the R script's crop (Chukotka, the high Arctic), so land and lakes
    # are re-read with a wider window; borders and provinces come from the project's basemap
    frame = box(X0 - 6_500_000, Y0 - 1_500_000, X1 + 1_500_000, Y1 + 3_000_000)
    lonlat = box(-180, 5, -10, 89.9).union(box(140, 40, 180, 89.9))

    def wide(name):
        return gpd.clip(geo._read(name), lonlat).to_crs(geo.CRS)

    land = unary_union(wide("ne_50m_land").geometry.buffer(0)).intersection(frame).simplify(TOL)
    lakes_g = wide("ne_50m_lakes")
    lakes_g = lakes_g[lakes_g.geometry.area > 1.5e9]          # the large lakes only
    lakes = unary_union(lakes_g.geometry).intersection(frame).simplify(TOL)
    # country borders (interior), province/state borders (faint)
    na = bm["countries"][bm["countries"]["ADM0_A3"].isin(["USA", "CAN", "MEX"])]
    cb = []
    g = list(na.geometry)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            s = g[i].boundary.intersection(g[j].boundary)
            if not s.is_empty:
                cb.append(s)
    borders = unary_union(cb).intersection(frame).simplify(TOL)
    a1 = bm["admin1"]
    inner = unary_union([p.boundary for p in a1.geometry]).intersection(land.buffer(-15_000)).intersection(frame)
    inner = inner.difference(borders.buffer(8_000)).simplify(TOL * 1.5)
    # waterlines: the classic engraver's offset coastlines, purely decorative (not bathymetry)
    water = []
    sea = frame.difference(land)
    for d in (45_000, 110_000, 200_000):
        ring = land.buffer(d, quad_segs=4).simplify(TOL * 2).boundary.intersection(sea)
        water.append(lines_of(ring.simplify(TOL * 2)))
    return {"land": polys_of(land), "lakes": polys_of(lakes), "borders": lines_of(borders),
            "admin": lines_of(inner), "water": water}


def graticule() -> list:
    out = []
    for label, xy in geo.graticule(lons=range(-180, -39, 10), lats=range(20, 81, 10)):
        ok = (xy[:, 0] > X0 - 9e5) & (xy[:, 0] < X1 + 9e5) & (xy[:, 1] > Y0 - 9e5) & (xy[:, 1] < Y1 + 9e5)
        xy = xy[ok]
        if len(xy) > 1:
            out.append({"label": label, "xy": np.round(xy / KM, 1).ravel().tolist()})
    return out


def procrustes(src: np.ndarray, dst: np.ndarray) -> np.ndarray:
    """Rotate/reflect/scale src onto dst (least squares), keep it centred on dst."""
    a = src - src.mean(0)
    b = dst - dst.mean(0)
    u, s, vt = np.linalg.svd(a.T @ b)
    r = u @ vt
    k = s.sum() / (a ** 2).sum()
    return a @ r * k + dst.mean(0)


def main() -> None:
    df = data.load_movements()
    nodes = pd.read_csv(DATA_PROCESSED / "nodes.csv", index_col=0)
    cent = pd.read_csv(DATA_PROCESSED / "centralities.csv", index_col=0)
    mods = pd.read_csv(DATA_PROCESSED / "modules.csv", index_col=0)
    edges = pd.read_csv(DATA_PROCESSED / "edges.csv")
    ids = list(nodes.index)

    nx, ny = geo.project(nodes["lon"], nodes["lat"])
    nodes["x"], nodes["y"] = nx, ny

    # ---- multispecies edges (no loops), with great-circle geometry
    e = edges[edges["from"] != edges["to"]].reset_index(drop=True)
    paths = geo.edge_geometries(e, nodes, n=22)
    key = {(a, b): i for i, (a, b) in enumerate(zip(e["from"], e["to"]))}
    mod = mods["Multispecies"].astype(int)
    within_w = e.loc[mod.loc[e["from"]].values == mod.loc[e["to"]].values, "weight"].sum() / e["weight"].sum()
    # loops are movements within a node: they belong to the node's module as well
    all_w = edges["weight"].sum()
    loops_w = edges.loc[edges["from"] == edges["to"], "weight"].sum()
    within_all = (e.loc[mod.loc[e["from"]].values == mod.loc[e["to"]].values, "weight"].sum() + loops_w) / all_w

    # ---- species edges (subset of the multispecies edge set)
    sp_edges = {}
    for sp in SPECIES:
        es = nw.edge_table(df[df["species"] == sp], drop_loops=True)
        sp_edges[sp] = [[key[(a, b)], round(float(w), 3)] for a, b, w in zip(es["from"], es["to"], es["weight"])]
    shared = {sp: int(((nodes[f"weight_{sp}"] > 0) & (nodes["use"] == "both")).sum()) for sp in SPECIES}
    # east/west overlap per species = nodes used by that species from both coasts
    sp_overlap = {}
    for sp in SPECIES:
        s = df[df["species"] == sp].groupby("to")["ew"].nunique()
        sp_overlap[sp] = int((s == 2).sum())

    # ---- network layout (topology only), aligned to geography for a readable morph
    u = nw.undirected(nw.build_graph(nodes[["weight"]], edges))
    random.seed(SEED)
    lay = u.layout_fruchterman_reingold(weights=np.log1p(np.array(u.es["weight"])) + 0.05, niter=4000)
    lay = np.asarray(lay.coords)
    order = [ids.index(v) for v in u.vs["node"]]
    geo_xy = nodes[["x", "y"]].to_numpy()[order]
    lay = procrustes(lay, geo_xy)
    lay_xy = pd.DataFrame(lay, index=u.vs["node"], columns=["lx", "ly"])
    nodes = nodes.join(lay_xy)

    # ---- priority (§6.4 of the notebook): top-quartile dPC or betweenness within species
    imp = pd.DataFrame(index=nodes.index)
    for sp, k in zip(SPECIES, ["b", "s", "w"]):
        used = nodes[f"weight_{sp}"] > 0
        q_d = cent.loc[used, f"dPC_{k}"].quantile(0.75)
        q_b = cent.loc[used, f"betweenness_{k}"].quantile(0.75)
        imp[sp] = used & ((cent[f"dPC_{k}"] >= q_d) | (cent[f"betweenness_{k}"] >= q_b))
    n_imp = imp.sum(axis=1)

    # ---- robustness (§6.5): remaining PC after removing nodes in metric order / at random
    P = mt.probability_matrix(edges, ids, norm="sum")
    a = nodes["weight"].to_numpy()
    pc0 = mt.pc_numerator(a, P)

    def attack(order_, n=10):
        keep = np.ones(len(ids), bool)
        pcs = [100.0]
        for v in order_[:n]:
            keep[ids.index(v)] = False
            pcs.append(100 * mt.pc_numerator(a[keep], P[np.ix_(keep, keep)]) / pc0)
        return pcs

    o_dpc = list(cent["dPC_all"].sort_values(ascending=False).index)
    o_bet = list(cent["betweenness_all"].sort_values(ascending=False).index)
    rng = np.random.default_rng(SEED)
    rand = np.array([attack(list(rng.permutation(ids))) for _ in range(100)])
    robust = {"dpc": attack(o_dpc), "bet": attack(o_bet), "rand": np.median(rand, 0).tolist(),
              "order_dpc": [int(v) for v in o_dpc[:10]], "order_bet": [int(v) for v in o_bet[:10]]}

    # ---- residency centroids (3,611), in chronological order of arrival
    t0 = pd.Timestamp("1999-01-01")
    df = df.assign(day=(pd.to_datetime(df["start"]) - t0).dt.days).sort_values("day")
    rx, ry = geo.project(df["lon"], df["lat"])
    res = {"x": r1(rx), "y": r1(ry), "sp": [SPECIES.index(s) for s in df["species"]],
           "node": df["to"].astype(int).tolist(), "day": df["day"].astype(int).tolist(),
           "year": df["year"].astype(int).tolist()}

    # ---- one real individual: white-winged scoter 39768 (captured in Quebec)
    BIRD = "39768"
    b = df[df["bird"] == BIRD].sort_values("start")
    bx, by = geo.project(b["lon"], b["lat"])
    legs = []
    lon, lat = b["lon"].to_numpy(), b["lat"].to_numpy()
    km_total = 0.0
    for i in range(len(b) - 1):
        gc = geo.great_circle(lon[i], lat[i], lon[i + 1], lat[i + 1], n=16)
        legs.append(np.round(gc / KM, 1).ravel().tolist())
        km_total += geo.GEOD.inv(lon[i], lat[i], lon[i + 1], lat[i + 1])[2] / KM
    track = {"bird": BIRD, "species": "WWSC", "capture": b["capture_reg"].iloc[0], "x": r1(bx), "y": r1(by),
             "season": b["season"].tolist(), "start": b["start"].tolist(), "end": b["end"].tolist(),
             "node": b["to"].astype(int).tolist(), "legs": legs, "km": round(km_total),
             "n_nodes": int(b["to"].nunique())}

    # ---- per node: weight by species x coast (for the species comparison)
    spew = df.pivot_table(index="to", columns=["species", "ew"], values="wt_ew", aggfunc="sum", fill_value=0.0)

    # ---- node records
    nrec = []
    for v in ids:
        r = nodes.loc[v]
        c = cent.loc[v]
        nrec.append({
            "id": int(v), "x": round(r["x"] / KM, 1), "y": round(r["y"] / KM, 1),
            "lx": round(r["lx"] / KM, 1), "ly": round(r["ly"] / KM, 1),
            "w": round(float(r["weight"]), 2), "use": r["use"], "place": r["place"], "flyway": r["flyway"],
            "season": r["dominant_season"], "birds": int(r["n_birds"]),
            "sp": [round(float(r[f"weight_{s}"]), 2) for s in SPECIES],
            "spew": [[round(float(spew.get((s, c_), pd.Series(dtype=float)).get(v, 0.0)), 2) for c_ in ("east", "west")]
                     for s in SPECIES],
            "east": round(float(r["weight_east"]), 2), "west": round(float(r["weight_west"]), 2),
            "indeg": round(float(c["indegree_all"]), 2), "outdeg": round(float(c["outdegree_all"]), 2),
            "bet": round(float(c["betweenness_all"]), 1), "dpc": round(float(c["dPC_all"]), 3),
            "mod": int(mods.at[v, "Multispecies"]),
            "spmod": [None if pd.isna(mods.at[v, c_]) else int(mods.at[v, c_])
                      for c_ in ["Black scoter", "Surf scoter", "White-winged scoter"]],
            "imp": [bool(imp.at[v, s]) for s in SPECIES], "nimp": int(n_imp.at[v]),
        })

    erec = [{"s": int(a_), "t": int(b_), "w": round(float(w), 3), "n": int(n_),
             "p": np.round(pth / KM, 1).ravel().tolist()}
            for a_, b_, w, n_, pth in zip(e["from"], e["to"], e["weight"], e["n_moves"], paths)]

    fly = [np.round(np.column_stack([x_, y_]) / KM, 1).ravel().tolist() for x_, y_ in geo.flyway_boundaries()]
    fly = [f for f in fly if len(f) > 4]
    fl = geo.flyways()
    fly_labels = {}
    for name, poly in zip(fl["flyway"], fl.geometry):
        clip = poly.intersection(box(-2_400_000, 500_000, 2_400_000, 3_100_000))
        if not clip.is_empty:
            p = clip.representative_point()
            fly_labels[name] = [round(p.x / KM, 1), round(p.y / KM, 1)]

    meta = {
        "n_res": int(len(df)), "n_birds": int(df["bird"].nunique()),
        "birds_sp": {s: int(df.loc[df["species"] == s, "bird"].nunique()) for s in SPECIES},
        "year0": int(df["year"].min()), "year1": int(df["year"].max()),
        "n_nodes": len(ids), "n_edges": int(len(e)), "n_loops": int((edges["from"] == edges["to"]).sum()),
        "use": nodes["use"].value_counts().to_dict(), "sp_overlap": sp_overlap, "shared_used": shared,
        "within_module_share": round(float(within_w), 4), "within_module_share_incl_loops": round(float(within_all), 4),
        "window_km": [X0 / KM, X1 / KM, Y0 / KM, Y1 / KM],
    }

    out = {"meta": meta, "nodes": nrec, "edges": erec, "sp_edges": sp_edges, "res": res, "track": track,
           "robust": robust, "flyways": fly, "flyway_labels": fly_labels, "grat": graticule(),
           **basemap_layers()}
    OUT.write_text("/* generated by build/make_data.py from the replication's data; do not edit */\n"
                   "window.DATA = " + json.dumps(out, separators=(",", ":"), ensure_ascii=False) + ";\n",
                   encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1e6:.2f} MB)")
    print(json.dumps(meta, indent=1))
    print("robust:", {k: [round(x, 1) for x in v] for k, v in robust.items() if k in ("dpc", "bet", "rand")})
    print("track:", track["km"], "km,", len(b), "residencies,", track["n_nodes"], "nodes", track["start"][0], track["end"][-1])


if __name__ == "__main__":
    main()

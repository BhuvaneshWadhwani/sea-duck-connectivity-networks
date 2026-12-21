# Replication notes

**Paper.** Lamb JS, Cooper-Mullin C, Gilliland SG, *et al.* (2024). *Evaluating conservation units using network analysis: a sea duck case study.* Frontiers in Ecology and the Environment 22(3): e2648. doi:10.1002/fee.2648

**Original materials** (Zenodo, doi:10.5281/zenodo.10137095, v1, CC-BY-4.0). The archive contains only two files, and both are in this repository byte-for-byte (MD5 checked against Zenodo):

| File | MD5 | Location here |
|---|---|---|
| `duck_nodes.csv` | `f2d73d2665deeecabad81c77fd251018` | `data/raw/duck_nodes.csv` |
| `Continental scoter network mapping.R` | `5604e532417967d08e8c69c87680cb3a` | `original/` |

The supplementary appendix (Appendix S1: Tables S1–S2, Figures S1–S4) and the Conefor output files that the R script reads (`node_importances_*.txt`) are **not** available. Numerical validation therefore relies on the main-text numbers and the colour and size scales printed on Figures 1–3.

---

## 1. Research question

How do individual telemetry tracks of three North American scoters (black scoter, BLSC; surf scoter, SUSC; white-winged scoter, WWSC) scale up to continental migratory connectivity? The study asks:

1. Which sites are important for single- and multi-species connectivity?
2. Do eastern and western populations overlap?
3. Do network modules ("conservation units") match the four management flyways (Pacific, Central, Mississippi, Atlantic)?

## 2. Data (`duck_nodes.csv`)

There are 3,611 rows × 38 columns. **One row is one movement (edge) of one tracked bird into a habitat centroid.** The upstream steps (Argos filtering, the bsam state-space model, residency periods, dropping the first centroid, NbClust clustering into 88 nodes) were done before this file was produced. They cannot be reproduced, because the raw tracks are not public.

| Column(s) | Meaning |
|---|---|
| `id` | Deployment id (481 unique). Stripping the trailing `_k` gives 476 birds: BLSC 155, SUSC 189, WWSC 133. |
| `species` | BLSC / SUSC / WWSC |
| `ew` | Capture region: `east` / `west` (Atlantic / Pacific capture sites) |
| `capture_reg`, `capture_subreg` | Capture region and site |
| `stage`, `site`, `season` | Annual-cycle stage of the centroid (W, S, B, M, …); season W/S/B/F |
| `lon`, `lat` | Centroid of the residency period (WGS84) |
| `duration`, `start`, `end`, `jstart`, `jend` | Length and dates of the residency period |
| `to`, `from` | **Node (cluster) id of this centroid and of the previous centroid (1–88).** This pair is the directed edge. 325 rows are self-moves (`to == from`). |
| `to_sea`, `from_sea`, `type`, `type2` | Season of origin and destination. `type2` ∈ {W: within-winter, SM: spring migration, B: within-breeding, WM: fall/molt migration} |
| `wt_*` | Pre-computed inverse-proportion weights, one per weighting scheme (below) |

**Weight columns.** Every scheme has a mean of about 1. Each is constant within its stratum.

| Column | Stratum it equalises | Used where in R |
|---|---|---|
| `wt_ew` | **Region only** (east 0.7207, west 1.6344) | **Main networks**, all main results |
| `wt_sp` | Species | Sensitivity |
| `wt_ind` | Individual | Sensitivity |
| `wt_indsp` | Individual × species | Sensitivity |
| `wt_cap` | Capture site | Sensitivity |
| `wt_dur` | Duration of use (days/365) | Sensitivity |
| `wt_spew` | Species × region | **Not used** (see ambiguity A2) |
| `wt_indspew` | Individual × species × region | Sensitivity |
| `wt_spewcap` | Species × region × capture | Not used |

**Missing values.** `site` (5) and `age` (11) are empty strings, not `NA`. R's `read.csv` keeps empty strings in character columns, so `na.omit(all_res)` in the R script removes **no rows**. The Python port reads with `keep_default_na=False` to reproduce this behaviour, and asserts it.

## 3. Analytical pipeline (R → Python mapping)

| # | R (line numbers in the original script) | What it does | Python (`src/seaduck`) |
|---|---|---|---|
| 1 | `read.csv` + `na.omit` (1–3) | Load data; add `spew = species.ew` | `data.load_movements()` |
| 2 | `ddply(.(to), weight=sum(wt_ew), lon=mean, lat=mean)` (25) | **Node table:** node weight = Σ `wt_ew` of centroids arriving in the node; position = mean centroid | `network.node_table()` |
| 3 | `ddply(.(from,to), weight=sum(wt_ew))` (26) | **Edge table:** directed, weight = Σ `wt_ew` of movements | `network.edge_table()` |
| 4 | `graph_from_data_frame(directed=T)`; `simplify(remove.loops=T)` (29–30) | Directed weighted graph without self-loops | `network.build_graph()` |
| 5 | `links_sp` per (from,to,species); delete other species' edges, then isolated vertices (95–172) | Single-species networks | `network.species_graph()` |
| 6 | `links_type` per (from,to,`type2`); W / B / SM / WM sub-networks (176–223) | Seasonal networks | `network.seasonal_graph()` |
| 7 | `as.undirected` (collapse, weights summed) + `cluster_leiden` (all, WWSC) / `cluster_louvain` (BLSC, SUSC); `modularity()` (228–252) | Modules and modularity | `community.py` |
| 8 | `tnet::degree_w(..., alpha=0.5)` (out and in) (548–567) | Opsahl generalised degree, k^(1−α)·s^α | `metrics.degree_w()` |
| 9 | `tnet::betweenness_w(alpha=0.5)` | Directed weighted betweenness, distance = 1/w^α | `metrics.betweenness_w()` |
| 10 | Export to **Conefor 2.6**: nodes = (id, weight); links = (from, to, w/Σw); PC, partial linkage, probabilities, deltas (569–606) | dPC = % loss of probability of connectivity on node removal | `metrics.conefor_dpc()` (re-implemented) |
| 11 | Species − all differences in betweenness and dPC (763–833) | Appendix S4 | notebook §04–05 |
| 12 | Eight alternative weightings; in/out/bet/dPC (links scaled by **max**, not sum); `lmer(value ~ type + (1|node))` (616–744) | Weighting sensitivity (Appendix S2) | `sensitivity.py` |
| 13 | ggplot2 + scatterpie maps in EPSG:5070, great-circle edges (`gcIntermediate`) (254–985) | Figures 1–3, S2–S4 | `geo.py`, `viz.py` |

### Parameters preserved

- Edge and node weight: `wt_ew`. Self-loops removed from the graph but **kept in node weights**, as in R.
- tnet α = 0.5 for degree and betweenness. Betweenness is directed (tnet auto-detects an asymmetric edge list) and not normalised.
- Undirected projection for community detection: `collapse` with summed weights (R igraph's `edge.attr.comb` default).
- `cluster_leiden` defaults: objective **CPM**, resolution 1, β = 0.01, 2 iterations, edge weights used.
- Conefor PC: node attribute = node weight; link probability p_ij = w_ij / Σw (main) or w_ij / max w (sensitivity); p*_ij = maximum-product path; PC ∝ ΣΣ a_i a_j p*_ij (i = j included). dPC_k = 100·(PC − PC_{−k})/PC.
- Map projection: EPSG:5070 (NAD83 / Conus Albers), as in the R `st_transform(..., 5070)`. Edges are great circles.

## 4. Results to reproduce

| Item | Paper value |
|---|---|
| Nodes in the multispecies network | 88 |
| Nodes used by east only / west only / both | 44 (50%) / 29 (33%) / 15 (17%) |
| Multispecies modules | 4 (1 east, 3 west), modularity = 0.55 |
| SUSC / BLSC / WWSC modules | 2 / 2 (isolated) / 3; modularity 0.49 / 0.51 / 0.53 |
| East–west module boundary | ≈106°W (SUSC); ≈113°W (BLSC, WWSC) |
| Fig. 2 colour-bar ranges | in-degree ≈ 50+, out-degree ≈ 60+, betweenness ≥ 1600, dPC ≈ 10–12.5 |
| Fig. 1 node-size key | 146 / 75 / 5 (Fig. 3a: 147 / 76 / 6) |
| Weighting sensitivity | CV of node rank: mean 0.27, range 0.00–1.64 |
| Qualitative claims | Coastal staging nodes (Nantucket Sound, St Lawrence, Salish Sea, SE & SW Alaska) have high in/out degree; betweenness high where E and W overlap at breeding/molt; BLSC E and W do not overlap; WWSC overlap broadly (Hudson Bay to NWT); SUSC in few nodes; western BLSC migrate shorter distances |

## 5. Ambiguities, inconsistencies and missing information

- **A1. Community detection method.** The paper text says label propagation, evaluated with Girvan–Newman modularity. The code uses `cluster_leiden` (whose R default objective is CPM, not modularity) for the full and WWSC networks, and `cluster_louvain` for BLSC and SUSC. Leiden-CPM at resolution 1 on these weights does not give 4 modules. For a Leiden object, `modularity(clp)` would also not return a Girvan–Newman score in R igraph. → We run all three methods: the literal code, label propagation as described in the text, and Louvain. Each runs over many seeds, the modularity distribution is reported, and the choice of partition is explained.
- **A2. Weighting.** The text says each centroid or edge is weighted "by the proportion … from that species *and* region". The code uses `wt_ew`, which is region-only. In the sensitivity block, the "spew" scheme is also computed from `wt_ew`, so it duplicates "ew". → We reproduce the code. As an extension we also run the scheme with `wt_spew`.
- **A3. Swapped labels in the sensitivity code.** `in_<scheme>` is computed with the default `type="out"`, and `out_<scheme>` with `type="in"`. → We use correct labels and note the swap.
- **A4. Conefor settings.** Conefor's handling of the two directions of a pair and of self-loop lines in the connection file is undocumented in the script. → We use a symmetric probability matrix, p = max(p_ij, p_ji), and ignore self-loops (p_ii = 1). The sum variant is shown to give near-identical rankings.
- **A5. tnet and self-loops.** The R `links` table passed to `degree_w` contains 78 self-loops. tnet's `as.tnet` drops self-loops with a warning, so we drop them; including them would raise the maxima slightly.
- **A5b. Zero-weight ties.** Under the duration weighting (`wt_dur`), movements into a 0-day residency have weight 0. A few aggregated edges therefore have zero strength, which would give an infinite tnet distance. → Non-positive ties are dropped before computing tnet metrics. The probability for such links in Conefor is 0 in any case.
- **A6. Undefined objects.** `scaled.sensitivity` (Figure S2 maps) and the east/west-split `nodes_type` columns used in the seasonal maps are never created in the script. → We rescale each metric to [0, 1] within a scheme for the S2-style maps, and split seasonal node weights by region ourselves.
- **A7. Sample sizes.** The paper gives 640 individuals (abstract) and 538 retained transmitters (methods). The file contains 476 birds and 481 deployments, presumably after the first centroid of each bird was dropped and single-centroid birds were removed. We cannot check this without the raw tracks.
- **A8. Node-size key.** Figure 1's largest legend circle is 146, but the maximum Σ`wt_ew` node weight is 184.7 (node 11, Bristol Bay). The key values were probably chosen as legend breaks, not data maxima; the minimum (5 vs 4.9) agrees.
- **A9. Flyway boundaries** (Figure 3a dashed lines) are not supplied. → As an extension we approximate them from US state and Canadian province membership. This is labelled as approximate.
- **A10. Stochasticity.** Louvain, Leiden and label propagation are randomised and the R script sets no seed. → We seed Python's RNG, which python-igraph uses, and report distributions over 1,000 runs.

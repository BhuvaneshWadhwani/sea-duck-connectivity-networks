# sea-duck-connectivity-networks

A Python replication and extension of

> Lamb JS, Cooper-Mullin C, Gilliland SG, *et al.* (2024). **Evaluating conservation units using network analysis: a sea duck case study.** *Frontiers in Ecology and the Environment* 22(3): e2648. [doi:10.1002/fee.2648](https://doi.org/10.1002/fee.2648)

The study turns 21 years of satellite telemetry for three North American scoters (black, surf and white-winged scoter) into spatial migratory networks: 88 habitat nodes, linked by directed bird movements. It uses these networks to identify important sites, to measure east–west population overlap, and to test whether network modules match the waterfowl management flyways.

This repository re-implements the authors' R workflow in Python from the original data and code. It validates the results against the paper, documents every discrepancy, and adds further analyses (significance of modularity, module stability, modules vs flyways, site prioritisation, robustness, interactive maps).

![Multispecies network](outputs/figures/Fig1_multispecies_network.png)

## Main deliverable

**[`notebooks/sea_duck_network_analysis.ipynb`](notebooks/sea_duck_network_analysis.ipynb)** runs from top to bottom.

| Section | Content |
|---|---|
| 00 Introduction | Research question, the paper, aims, visual key |
| 01 Data | Checksum against Zenodo, column dictionary, data-quality checks, how the weights are constructed |
| 02 Preparation | The R preprocessing, reproduced exactly; node and edge tables |
| 03 Networks | Multispecies, species and seasonal networks; validation of node counts |
| 04 Analysis | tnet-equivalent degree and betweenness, Conefor-equivalent dPC, community detection ensembles, connectivity, species comparisons, weighting sensitivity |
| 05 Paper results | Figures 1, 2, 3, S2 and S4 reproduced; table of paper vs replication |
| 06 Extensions | Module stability, null models, modules vs flyways, priority sites, robustness, migration distance, alternative weighting, interactive explorers |
| 07 Conclusions | Findings, conservation implications, limitations |

[`REPLICATION_NOTES.md`](REPLICATION_NOTES.md) covers the research question, data structure, the line-by-line R → Python mapping, the preserved parameters and all ambiguities (A1–A10).

## Key results

| Result | Paper | This replication | Status |
|---|---|---|---|
| Nodes | 88 | 88 | Reproduced |
| East-only / west-only / shared nodes | 44 / 29 / 15 | 44 / 30 / 14 | Reproduced (±1 node) |
| Black scoter E–W overlap | none | none | Reproduced |
| In- / out-degree range | ≈ 50 / ≈ 60 | 50.6 / 62.4 | Reproduced |
| Betweenness, dPC | pattern; top dPC in SW Alaska | same pattern; Bristol Bay top; maxima differ | Approximate |
| Multispecies modules (Q) | 4 (0.55) | 3 by label propagation (0.561); 4 at the modularity optimum (0.566) | Partly reproduced |
| Surf / black / white-winged scoter modules (Q) | 2 (0.49) / 2 (0.51) / 3 (0.53) | 2 (0.489) / 2 (0.497) / 3 (0.541) | Reproduced |
| E–W boundary | ≈ 106°W SUSC, ≈ 113°W WWSC | 105°W, 113°W | Reproduced |
| Rank CV across 8 weightings | mean 0.27 (0–1.64) | mean 0.29 (0–1.75) | Reproduced |

Main discrepancies:

1. **Community detection.** The R script's `cluster_leiden` uses its CPM default and fragments the networks into 12–40 modules. The paper's numbers are recovered with the method its text describes: label propagation evaluated by modularity.
2. **Multispecies modules.** The paper's "1 east + 3 west" configuration was not recovered. The nodes that would form the third western module are exactly the least stably assigned ones.
3. **Betweenness and dPC scales.** These differ from the paper's colour bars. The Conefor outputs were never archived, so the cause cannot be confirmed.

**Extensions** (labelled as such in the notebook):

* Modularity far exceeds degree-preserving null networks (z = 5.7–32).
* Modules agree only moderately with administrative flyways (ARI 0.52–0.59). Every module except south-west Alaska spans two or more flyways, and the Pacific flyway is split.
* Ten heavily used staging and wintering sites hold about half of the network's probability of connectivity. East–west connectivity runs through 14 shared interior nodes in parallel, with no single bottleneck.
* Single-species critical sites form a set distinct from the multispecies hotspots.
* Western black scoters make the shortest migrations, as the paper states.

## Presentation

[`docs/presentation/index.html`](docs/presentation/index.html) is an animated, map-based presentation of the study. Each slide re-stages one shared map: tracked residencies, nodes, edges, communities, flyways and the robustness analysis. Everything drawn comes from the replication's own data. To present it, open the file in a browser; it works offline from `file://`. Advance with one click, or with → / Space; each slide's animation then plays and settles by itself. Use ← to go back, F for full screen, and `#n` in the URL to open slide *n* directly. If the processed data changes, regenerate the data file with `python docs/presentation/build/make_data.py`. The three scoter heads are drawn for the deck, after the black-and-white convention of the paper's Fig. 1.

## Repository layout

```text
├── docs/presentation/              animated presentation (index.html, data.js, build/make_data.py)
├── data/
│   ├── raw/duck_nodes.csv            original movement table (Zenodo, MD5-verified, unmodified)
│   ├── external/naturalearth/        Natural Earth 1:50m basemap layers (public domain)
│   └── processed/                    tables written by the notebook (nodes, edges, centralities, modules, ...)
├── notebooks/sea_duck_network_analysis.ipynb
├── original/                         the original R script and the paper (PDF)
├── outputs/
│   ├── figures/                      all static figures (PNG)
│   └── interactive/                  Plotly network and node-importance explorers (HTML)
├── src/seaduck/                      reusable implementation
│   ├── data.py         loading with R read.csv / na.omit semantics
│   ├── network.py      node/edge tables, multispecies, species and seasonal igraph networks
│   ├── metrics.py      tnet degree_w / betweenness_w, Conefor PC / dPC
│   ├── community.py    seeded community-detection ensembles, modularity, ARI / NMI, null models
│   ├── sensitivity.py  eight weighting schemes, mixed models, rank CV
│   ├── geo.py          EPSG:5070 projection, basemap, great circles, approximate flyways, place names
│   ├── viz.py          figure style and cartographic helpers
│   └── interactive.py  Plotly explorers
├── REPLICATION_NOTES.md
└── requirements.txt
```

## Setup

Python ≥ 3.11 is required. The notebook was run with Python 3.13, python-igraph 1.0, pandas 3.1, geopandas 1.2, statsmodels 0.15 and plotly 7.2.

```bash
python -m venv .venv
.venv\Scripts\activate            # Windows  (source .venv/bin/activate on macOS/Linux)
pip install -r requirements.txt
python -m ipykernel install --user --name sea-duck --display-name "Python 3 (sea-duck)"

# run everything top to bottom (about 6 minutes; 1,000-run community ensembles dominate)
jupyter nbconvert --to notebook --execute --inplace notebooks/sea_duck_network_analysis.ipynb
```

All paths are relative to the repository root, all stochastic steps are seeded (`SEED = 2024`), and the basemap data is included, so the notebook runs offline. The embedded interactive maps load plotly.js from its CDN.

## Methods in brief

* **Nodes** are the 88 published habitat clusters. A node's weight is the sum of `wt_ew` over the centroids in it, and its position is the mean centroid.
* **Edges** are directed movements between consecutive residencies. An edge's weight is the region-balanced movement count (Σ `wt_ew`). Self-loops are removed from the graph.
* **Centrality** follows Opsahl's generalised degree, k^(1−α) s^α, and weighted betweenness with distance 1/w^α (α = 0.5), as in `tnet`. dPC is a re-implementation of Conefor's probability of connectivity: maximum-product paths and node-removal deltas.
* **Modules** come from 1,000 seeded runs each of label propagation, Louvain and Leiden (CPM and modularity objectives) on the weight-summed undirected graph. The most frequent label-propagation solution is reported.
* **Maps** use NAD83 / Conus Albers (EPSG:5070), as the original R code does, with great-circle edges.

## Data, licence and attribution

The movement data and R script are by Juliet S. Lamb *et al.* and are published on Zenodo ([doi:10.5281/zenodo.10137095](https://doi.org/10.5281/zenodo.10137095)) under CC-BY-4.0. The paper PDF in `original/` is included for reference only. Basemap layers are from [Natural Earth](https://www.naturalearthdata.com/) (public domain). The code in this repository is released under the licence in [`LICENSE`](LICENSE).

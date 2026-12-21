"""Python replication of Lamb et al. (2024), *Evaluating conservation units using
network analysis: a sea duck case study*, Front Ecol Environ 22(3): e2648.

Modules
-------
data        loading the original movement table exactly as R's read.csv does
network     node / edge tables and igraph networks (multispecies, species, seasonal)
metrics     tnet-equivalent weighted degree & betweenness, Conefor-equivalent PC / dPC
community   community detection ensembles and modularity
sensitivity alternative weighting schemes, mixed models, rank CV
geo         projection, basemap, great-circle edges, approximate flyways, place names
viz         the static figure style and map-drawing helpers
interactive Plotly explorers
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA_RAW = ROOT / "data" / "raw"
DATA_PROCESSED = ROOT / "data" / "processed"
DATA_EXTERNAL = ROOT / "data" / "external"
FIGURES = ROOT / "outputs" / "figures"
INTERACTIVE = ROOT / "outputs" / "interactive"

SPECIES = ["BLSC", "SUSC", "WWSC"]
SPECIES_NAMES = {
    "BLSC": "Black scoter",
    "SUSC": "Surf scoter",
    "WWSC": "White-winged scoter",
}
SEASONS = ["W", "S", "B", "F"]
SEASON_NAMES = {"W": "Winter", "S": "Spring migration", "B": "Breeding", "F": "Fall migration / molt"}
REGIONS = ["east", "west"]

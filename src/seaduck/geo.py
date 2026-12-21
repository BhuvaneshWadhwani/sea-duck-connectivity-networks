"""Projection, basemap, great-circle edges, approximate flyways and place names."""

from __future__ import annotations

from functools import lru_cache

import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
from shapely.geometry import LineString, box

from . import DATA_EXTERNAL

# EPSG:5070 NAD83 / Conus Albers: the CRS of every map in the R script.
CRS = "EPSG:5070"
# R: st_crop(area, xmin=-4811850, xmax=3559385, ymin=205857, ymax=6102700)
EXTENT = (-4811850, 3559385, 205857, 6102700)
NE_DIR = DATA_EXTERNAL / "naturalearth"
GEOD = Geod(ellps="WGS84")
_TO_MAP = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)


def project(lon, lat):
    return _TO_MAP.transform(np.asarray(lon), np.asarray(lat))


def _read(name: str) -> gpd.GeoDataFrame:
    return gpd.read_file(f"zip://{(NE_DIR / (name + '.zip')).as_posix()}")


@lru_cache(maxsize=None)
def basemap() -> dict[str, gpd.GeoDataFrame]:
    """Natural Earth 1:50m land, lakes, country and state/province polygons,
    projected to EPSG:5070 and clipped to the study extent (R used 1:10m land)."""
    frame = gpd.GeoSeries([box(EXTENT[0], EXTENT[2], EXTENT[1], EXTENT[3])], crs=CRS)
    # pre-clip in lon/lat to the western hemisphere north of 5°N so that far-away
    # polygons are not distorted by the conic projection
    window = box(-180, 5, -10, 89)
    out = {}
    for key, name in [("land", "ne_50m_land"), ("lakes", "ne_50m_lakes"),
                      ("countries", "ne_50m_admin_0_countries"),
                      ("admin1", "ne_50m_admin_1_states_provinces")]:
        g = _read(name)
        g = gpd.clip(g, window)
        g = g.to_crs(CRS)
        g = gpd.clip(g, frame.buffer(5e5).iloc[0])
        out[key] = g
    out["admin1"] = out["admin1"][out["admin1"]["iso_a2"].isin(["US", "CA"])]
    return out


def great_circle(lon1, lat1, lon2, lat2, n: int = 64) -> np.ndarray:
    """Projected great-circle arc (R: ``geosphere::gcIntermediate``)."""
    pts = GEOD.npts(lon1, lat1, lon2, lat2, n)
    lons = [lon1] + [p[0] for p in pts] + [lon2]
    lats = [lat1] + [p[1] for p in pts] + [lat2]
    x, y = project(lons, lats)
    return np.column_stack([x, y])


def edge_geometries(edges: pd.DataFrame, nodes: pd.DataFrame, n: int = 48) -> list[np.ndarray]:
    return [great_circle(nodes.at[a, "lon"], nodes.at[a, "lat"], nodes.at[b, "lon"], nodes.at[b, "lat"], n)
            for a, b in zip(edges["from"], edges["to"])]


def edge_length_km(edges: pd.DataFrame, nodes: pd.DataFrame) -> np.ndarray:
    _, _, d = GEOD.inv(nodes.loc[edges["from"], "lon"].to_numpy(), nodes.loc[edges["from"], "lat"].to_numpy(),
                       nodes.loc[edges["to"], "lon"].to_numpy(), nodes.loc[edges["to"], "lat"].to_numpy())
    return d / 1000


# --------------------------------------------------------------------------- flyways
# Approximate administrative waterfowl flyways (USFWS / CWS) by state/province.
# Montana, Wyoming, Colorado and New Mexico are split by the continental divide
# in reality; here they are assigned wholly to the Central flyway. Nunavut is
# assigned to the Mississippi flyway. Mexico is assigned to the Pacific flyway.
FLYWAY_OF = {
    **dict.fromkeys(["AK", "WA", "OR", "CA", "NV", "ID", "UT", "AZ", "HI", "BC", "YT"], "Pacific"),
    **dict.fromkeys(["MT", "WY", "CO", "NM", "ND", "SD", "NE", "KS", "OK", "TX", "AB", "SK", "NT"], "Central"),
    **dict.fromkeys(["MN", "WI", "MI", "IA", "IL", "IN", "OH", "MO", "AR", "KY", "TN", "LA", "MS", "AL",
                     "MB", "ON", "NU"], "Mississippi"),
    **dict.fromkeys(["ME", "NH", "VT", "MA", "RI", "CT", "NY", "NJ", "PA", "DE", "MD", "DC", "VA", "WV",
                     "NC", "SC", "GA", "FL", "QC", "NB", "NS", "PE", "NL"], "Atlantic"),
}
FLYWAYS = ["Pacific", "Central", "Mississippi", "Atlantic"]


@lru_cache(maxsize=None)
def flyways() -> gpd.GeoDataFrame:
    bm = basemap()
    a = bm["admin1"].copy()
    a["flyway"] = a["postal"].map(FLYWAY_OF)
    mex = bm["countries"][bm["countries"]["ADM0_A3"] == "MEX"][["geometry"]].assign(flyway="Pacific")
    fw = pd.concat([a[["flyway", "geometry"]].dropna(), mex])
    return gpd.GeoDataFrame(fw, crs=CRS).dissolve("flyway").reset_index()


@lru_cache(maxsize=None)
def flyway_boundaries(min_length: float = 5e4) -> list[tuple[np.ndarray, np.ndarray]]:
    """Shared (interior) boundaries between neighbouring flyways, as line parts."""
    from shapely.ops import linemerge
    geoms = list(flyways().geometry)
    out = []
    for i in range(len(geoms)):
        for j in range(i + 1, len(geoms)):
            s = geoms[i].boundary.intersection(geoms[j].boundary)
            if s.is_empty:
                continue
            parts = [p for p in getattr(s, "geoms", [s]) if p.geom_type in ("LineString", "MultiLineString")]
            if not parts:
                continue
            merged = linemerge(parts) if len(parts) > 1 else parts[0]
            for p in getattr(merged, "geoms", [merged]):
                if p.length > min_length:
                    xs, ys = p.xy
                    out.append((np.asarray(xs), np.asarray(ys)))
    return out


def assign_flyway(nodes: pd.DataFrame) -> pd.Series:
    """Flyway of the nearest state/province polygon (most nodes are coastal or at sea)."""
    x, y = project(nodes["lon"], nodes["lat"])
    pts = gpd.GeoDataFrame({"node": nodes.index}, geometry=gpd.points_from_xy(x, y), crs=CRS)
    j = gpd.sjoin_nearest(pts, flyways(), how="left").drop_duplicates("node")
    return j.set_index("node")["flyway"]


# --------------------------------------------------------------------------- place names
# Approximate reference localities used only to give nodes readable names.
# A node is named after the nearest locality within 300 km; otherwise by coordinates.
LOCALITIES = {
    "Yukon–Kuskokwim Delta": (-164.5, 61.0), "Bristol Bay": (-158.5, 58.4),
    "N Alaska Peninsula": (-161.5, 55.8), "Aleutians / S Alaska Peninsula": (-165.5, 54.3),
    "Norton Sound / Seward Pen.": (-162.0, 65.0), "Kodiak / Shelikof Strait": (-153.0, 57.7),
    "Cook Inlet": (-152.5, 60.0), "Prince William Sound": (-146.8, 60.6),
    "Yakutat / Gulf of Alaska": (-140.0, 59.8), "Southeast Alaska": (-134.5, 57.8),
    "Haida Gwaii / Hecate Strait": (-130.8, 53.8), "Central BC coast": (-128.0, 52.5),
    "Salish Sea (Strait of Georgia)": (-123.6, 49.3), "Puget Sound": (-122.6, 47.6),
    "N California / Oregon coast": (-124.2, 42.0), "San Francisco Bay": (-122.3, 37.8),
    "S California Bight": (-118.0, 33.4), "Interior Alaska (Yukon Flats)": (-146.0, 66.5),
    "N Yukon / Old Crow Flats": (-139.5, 67.6), "Mackenzie Delta": (-134.5, 68.5),
    "Peel Plateau / lower Mackenzie": (-128.5, 67.5), "Great Bear Lake region": (-121.5, 66.0),
    "Mackenzie River (mid)": (-121.0, 62.8), "Great Slave Lake": (-113.5, 61.7),
    "N Alberta / Slave R. lowlands": (-115.5, 59.5), "Peace–Athabasca region": (-112.5, 58.0),
    "Central Alberta lakes": (-113.5, 54.5), "Liard / upper Mackenzie": (-123.0, 60.0),
    "Thelon / E Northwest Terr.": (-104.0, 62.5), "Kivalliq coast (W Hudson Bay)": (-94.5, 60.0),
    "Churchill / Nelson estuary": (-94.0, 58.0), "Hudson Bay lowlands (Ontario)": (-87.5, 55.5),
    "James Bay": (-80.0, 52.5), "E Hudson Bay (Nunavik)": (-77.5, 57.0),
    "Ungava / N Québec interior": (-71.5, 56.5), "Labrador coast": (-60.0, 55.0),
    "Central Québec–Labrador": (-66.0, 53.5), "N Gulf of St Lawrence": (-62.5, 50.2),
    "St Lawrence estuary": (-69.0, 48.6), "Gaspé / Chaleur Bay": (-65.5, 48.2),
    "S Gulf of St Lawrence": (-63.5, 46.6), "Bay of Fundy / Nova Scotia": (-65.8, 44.8),
    "Gulf of Maine": (-69.0, 43.8), "Massachusetts Bay": (-70.6, 42.6),
    "Nantucket Sound": (-70.2, 41.4), "Long Island Sound": (-72.6, 41.0),
    "New York Bight": (-73.8, 40.3), "Delaware Bay / NJ coast": (-75.0, 39.0),
    "Chesapeake Bay": (-76.2, 37.9), "Pamlico Sound (NC)": (-76.0, 35.3),
    "South Atlantic Bight": (-80.5, 32.0), "Lake Ontario": (-77.5, 43.7),
    "Lake Erie / Huron": (-81.0, 43.0), "Baja California": (-115.5, 30.5),
}


def place_names(nodes: pd.DataFrame, max_km: float = 300.0) -> pd.Series:
    names = list(LOCALITIES)
    ref = np.array([LOCALITIES[k] for k in names])
    out = {}
    for nid, row in nodes.iterrows():
        _, _, d = GEOD.inv(np.full(len(ref), row["lon"]), np.full(len(ref), row["lat"]), ref[:, 0], ref[:, 1])
        i = int(np.argmin(d))
        out[nid] = names[i] if d[i] / 1000 <= max_km else f"{row['lat']:.1f}°N {abs(row['lon']):.1f}°W"
    return pd.Series(out, name="place").rename_axis("node")


def graticule(lons=range(-180, -39, 20), lats=range(20, 81, 10)) -> list[tuple[str, np.ndarray]]:
    """Projected graticule lines with labels (meridians and parallels)."""
    lines = []
    for lon in lons:
        la = np.linspace(15, 80, 120)
        x, y = project(np.full_like(la, lon), la)
        lines.append((f"{abs(lon)}°W", np.column_stack([x, y])))
    for lat in lats:
        lo = np.linspace(-190, -30, 300)
        x, y = project(lo, np.full_like(lo, lat))
        lines.append((f"{lat}°N", np.column_stack([x, y])))
    return lines

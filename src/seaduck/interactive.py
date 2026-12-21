"""Interactive Plotly explorers (extensions; saved to outputs/interactive)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from . import INTERACTIVE
from .viz import EDGE, INK, INK_2, LAND, MODULE_COLORS, OCEAN

# conic equal-area with the parallels / central meridian of EPSG:5070
GEO = dict(
    projection=dict(type="conic equal area", parallels=[29.5, 45.5], rotation=dict(lon=-100)),
    lonaxis=dict(range=[-172, -52]), lataxis=dict(range=[28, 72]),
    showland=True, landcolor=LAND, showocean=True, oceancolor=OCEAN,
    showlakes=True, lakecolor=OCEAN, showcountries=True, countrycolor="#AEB9BF",
    showsubunits=True, subunitcolor="#D5DADD", coastlinecolor="#AEB9BF", coastlinewidth=0.6,
    lataxis_showgrid=True, lonaxis_showgrid=True, lataxis_gridcolor="white", lonaxis_gridcolor="white",
    bgcolor="white",
)
LAYOUT = dict(
    font=dict(family="Segoe UI, Arial, sans-serif", size=12, color=INK),
    paper_bgcolor="white", margin=dict(l=10, r=10, t=70, b=10), height=640,
    hoverlabel=dict(bgcolor="white", bordercolor="#AEB9BF", font=dict(color=INK)),
)


def _edge_traces(edges: pd.DataFrame, nodes: pd.DataFrame, name: str, wmax: float, visible=True):
    """Edges binned into weight classes (Plotly lines share one width per trace)."""
    bins = [(0, 0.1, 0.5, 0.18), (0.1, 0.3, 1.1, 0.32), (0.3, 1.01, 2.4, 0.55)]
    out = []
    f = edges["weight"] / wmax
    for lo, hi, width, alpha in bins:
        e = edges[(f > lo) & (f <= hi)]
        lon, lat = [], []
        for a, b in zip(e["from"], e["to"]):
            lon += [nodes.at[a, "lon"], nodes.at[b, "lon"], None]
            lat += [nodes.at[a, "lat"], nodes.at[b, "lat"], None]
        out.append(go.Scattergeo(lon=lon, lat=lat, mode="lines", hoverinfo="skip", showlegend=False,
                                 line=dict(width=width, color=f"rgba(43,58,68,{alpha})"),
                                 name=name, visible=visible))
    return out


def network_explorer(views: dict, path=None) -> go.Figure:
    """``views``: label -> dict(edges, nodes, module, hover). One button per view.

    ``nodes`` must have lon, lat, weight; ``module`` is a Series of module ids;
    ``hover`` a Series of preformatted HTML strings.
    """
    fig = go.Figure()
    spans = []
    for i, (label, v) in enumerate(views.items()):
        vis = i == 0
        start = len(fig.data)
        nd = v["nodes"]
        wmax = v["edges"]["weight"].max()
        for tr in _edge_traces(v["edges"], nd, label, wmax, vis):
            fig.add_trace(tr)
        for m in sorted(v["module"].unique()):
            sel = v["module"][v["module"] == m].index
            fig.add_trace(go.Scattergeo(
                lon=nd.loc[sel, "lon"], lat=nd.loc[sel, "lat"], mode="markers",
                marker=dict(size=4 + 26 * np.sqrt(nd.loc[sel, "weight"] / nd["weight"].max()),
                            color=MODULE_COLORS[(int(m) - 1) % len(MODULE_COLORS)],
                            line=dict(color="white", width=0.8), opacity=0.92),
                text=v["hover"].loc[sel], hovertemplate="%{text}<extra></extra>",
                name=f"Module {m}", legendgroup=label, visible=vis))
        spans.append((start, len(fig.data)))
    buttons = []
    for (label, v), (a, b) in zip(views.items(), spans):
        vis = [a <= k < b for k in range(len(fig.data))]
        buttons.append(dict(label=label, method="update",
                            args=[{"visible": vis},
                                  {"title.text": f"<b>Scoter migratory network</b> · {label}"
                                                 f"<br><span style='font-size:12px;color:{INK_2}'>"
                                                 f"{v.get('subtitle', '')}</span>"}]))
    first = next(iter(views))
    fig.update_layout(
        **LAYOUT, geo=GEO,
        title=dict(text=f"<b>Scoter migratory network</b> · {first}<br><span style='font-size:12px;"
                        f"color:{INK_2}'>{views[first].get('subtitle', '')}</span>", x=0.01),
        legend=dict(title="Module", x=0.01, y=0.05, bgcolor="rgba(255,255,255,0.8)"),
        updatemenus=[dict(type="buttons", direction="right", x=0.99, xanchor="right", y=1.08,
                          buttons=buttons, bgcolor="white", bordercolor="#AEB9BF", showactive=True)],
    )
    if path:
        INTERACTIVE.mkdir(parents=True, exist_ok=True)
        fig.write_html(INTERACTIVE / path, include_plotlyjs="cdn")
    return fig


def importance_explorer(nodes: pd.DataFrame, edges: pd.DataFrame, metrics: pd.DataFrame,
                        hover: pd.Series, labels: dict, path=None) -> go.Figure:
    """One dropdown option per metric; nodes coloured on a sequential scale."""
    fig = go.Figure()
    for tr in _edge_traces(edges, nodes, "edges", edges["weight"].max()):
        tr.line.color = "rgba(43,58,68,0.12)"
        fig.add_trace(tr)
    n_edge = len(fig.data)
    cols = list(labels)
    size = 5 + 24 * np.sqrt(nodes["weight"] / nodes["weight"].max())
    for i, c in enumerate(cols):
        order = metrics[c].sort_values().index  # high values drawn on top
        fig.add_trace(go.Scattergeo(
            lon=nodes.loc[order, "lon"], lat=nodes.loc[order, "lat"], mode="markers",
            marker=dict(size=size.loc[order], color=metrics.loc[order, c], colorscale="Tealgrn",
                        cmin=metrics[c].min(), cmax=metrics[c].max(),
                        colorbar=dict(title=labels[c], thickness=12, len=0.5, x=0.02, y=0.45),
                        line=dict(color="white", width=0.7), opacity=0.95),
            text=hover.loc[order], hovertemplate="%{text}<extra></extra>", showlegend=False,
            visible=i == 0, name=labels[c]))
    buttons = [dict(label=labels[c], method="update",
                    args=[{"visible": [True] * n_edge + [j == i for j in range(len(cols))]}])
               for i, c in enumerate(cols)]
    fig.update_layout(**LAYOUT, geo=GEO,
                      title=dict(text="<b>Node importance</b> · multispecies network "
                                      f"<span style='font-size:12px;color:{INK_2}'>(symbol area ∝ node weight)</span>",
                                 x=0.01),
                      updatemenus=[dict(buttons=buttons, x=0.99, xanchor="right", y=1.08, bgcolor="white",
                                        bordercolor="#AEB9BF")])
    if path:
        INTERACTIVE.mkdir(parents=True, exist_ok=True)
        fig.write_html(INTERACTIVE / path, include_plotlyjs="cdn")
    return fig

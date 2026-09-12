# tools/magent_tools/graph_tools.py
# -*- coding: utf-8 -*-

import pandas as pd
import igraph as ig


def build_weighted_igraph(edges_df: pd.DataFrame):
    edges_df = edges_df.copy()

    w_mean = edges_df["weight"].mean()
    w_std = edges_df["weight"].std()
    if pd.isna(w_std) or w_std == 0:
        w_min, w_max = edges_df["weight"].min(), edges_df["weight"].max()
    else:
        w_min = max(edges_df["weight"].min(), w_mean - 4 * w_std)
        w_max = min(edges_df["weight"].max(), w_mean + 4 * w_std)

    edges_df["weight_clipped"] = edges_df["weight"].clip(lower=w_min, upper=w_max)

    G = ig.Graph.TupleList(
        edges_df[["gene1", "gene2", "weight_clipped"]].itertuples(index=False),
        weights=True,
        directed=False
    )
    G.es["weight"] = [float(w) for w in G.es["weight"]]

    return G, edges_df
# tools/dewr_tools/gat_tools.py
# -*- coding: utf-8 -*-

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from scipy.sparse import csr_matrix, lil_matrix
from torch_geometric.data import Data
from torch_geometric.nn import GATConv


def topk_sparse(matrix: np.ndarray, k: int = 50) -> csr_matrix:
    n = matrix.shape[0]
    lil = lil_matrix((n, n), dtype=np.float32)
    for i in range(n):
        row = matrix[i].copy()
        row[i] = 0.0
        nz = np.where(row > 0)[0]
        if len(nz) == 0:
            continue
        kk = min(k, len(nz))
        topk_idx = nz[np.argpartition(row[nz], -kk)[-kk:]]
        for j in topk_idx:
            if row[j] > 0:
                lil[i, j] = row[j]
    return lil.tocsr()


class SemanticGAT(nn.Module):
    def __init__(
        self,
        in_channels: int = 768,
        hidden_channels: int = 256,
        out_channels: int = 128,
        heads: int = 4,
        dropout: float = 0.3
    ):
        super().__init__()
        self.dropout = dropout

        self.gat1 = GATConv(
            in_channels, hidden_channels, heads=heads,
            dropout=dropout, concat=True
        )
        self.gat2 = GATConv(
            hidden_channels * heads, out_channels, heads=1,
            dropout=dropout, concat=False
        )

        self.norm1 = nn.LayerNorm(hidden_channels * heads)
        self.norm2 = nn.LayerNorm(out_channels)

    def forward(self, x, edge_index):
        x = F.dropout(x, p=self.dropout, training=self.training)
        x = self.gat1(x, edge_index)
        x = self.norm1(x)
        x = F.elu(x)

        x = F.dropout(x, p=self.dropout, training=self.training)
        x = self.gat2(x, edge_index)
        x = self.norm2(x)
        return x


def train_semantic_gat(
    gene_embeddings: dict,
    genes_order: list,
    edge_index: torch.Tensor,
    device: torch.device,
    hidden_channels: int = 256,
    out_channels: int = 128,
    heads: int = 4,
    epochs: int = 50,
    lr: float = 1e-3,
    neg_ratio: int = 3,
    dropout: float = 0.3
):
    X = np.array([gene_embeddings[g] for g in genes_order], dtype=np.float32)
    x = torch.tensor(X, device=device)

    data = Data(x=x, edge_index=edge_index.to(device))
    model = SemanticGAT(
        in_channels=x.shape[1],
        hidden_channels=hidden_channels,
        out_channels=out_channels,
        heads=heads,
        dropout=dropout
    ).to(device)

    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-5)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=epochs)

    pos_src = edge_index[0].to(device)
    pos_dst = edge_index[1].to(device)
    E = edge_index.shape[1]
    N = len(genes_order)

    criterion = torch.nn.BCEWithLogitsLoss()

    model.train()
    for epoch in range(epochs):
        optimizer.zero_grad()

        z = model(data.x, data.edge_index)
        z = F.normalize(z, dim=-1)

        pos_sim = (z[pos_src] * z[pos_dst]).sum(dim=-1)
        pos_label = torch.ones_like(pos_sim, device=device)

        neg_src = pos_src.repeat(neg_ratio)
        neg_dst = torch.randint(0, N, (E * neg_ratio,), dtype=torch.long, device=device)
        neg_sim = (z[neg_src] * z[neg_dst]).sum(dim=-1)
        neg_label = torch.zeros_like(neg_sim, device=device)

        logits = torch.cat([pos_sim, neg_sim], dim=0)
        labels = torch.cat([pos_label, neg_label], dim=0)

        logits = torch.nan_to_num(logits, nan=0.0, posinf=1.0, neginf=-1.0)
        loss = criterion(logits, labels)
        loss.backward()
        optimizer.step()
        scheduler.step()

    model.eval()
    with torch.no_grad():
        z_final = model(data.x, data.edge_index)
        z_final = F.normalize(z_final, dim=-1).cpu().numpy()

    return z_final


def build_semantic_from_gat(refined_embeddings: np.ndarray, topk: int = 50, threshold: float = 0.3):
    sim = refined_embeddings @ refined_embeddings.T
    sim = np.clip(sim, 0, 1)
    np.fill_diagonal(sim, 0.0)
    sim[sim < threshold] = 0.0
    return topk_sparse(sim, k=topk)
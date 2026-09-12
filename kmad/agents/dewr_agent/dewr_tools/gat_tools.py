# agents/dewr_agent/dewr_tools/gat_tools.py
# -*- coding: utf-8 -*-
"""Graph-attention refinement of the K-Agent embeddings.

Only ``train_semantic_gat`` is on the frozen path; it is called by
``dewr_gat_core.refine_embeddings``.  ``torch_geometric`` is optional: when it is absent the
in-module ``DenseGATConv`` is used instead, and the choice is recorded in the run manifest
as ``gat_backend``.  The frozen results were produced with the fallback backend.

``topk_sparse`` and ``build_semantic_from_gat`` below are the historical sparse-term
builders.  They are NOT used by the frozen pipeline -- see the deprecation note on
``build_semantic_from_gat`` -- and are kept only so that the historical configuration can
still be reconstructed for comparison.
"""

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from scipy.sparse import csr_matrix, lil_matrix
try:
    from torch_geometric.data import Data
    from torch_geometric.nn import GATConv
    HAS_TORCH_GEOMETRIC = True
except ImportError:
    HAS_TORCH_GEOMETRIC = False

    class Data:
        def __init__(self, x, edge_index):
            self.x = x
            self.edge_index = edge_index

    GATConv = None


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



class DenseGATConv(nn.Module):
    """Torch-only fallback for small graphs when torch_geometric is unavailable."""

    def __init__(self, in_channels, out_channels, heads=1, dropout=0.0, concat=True):
        super().__init__()
        self.in_channels = in_channels
        self.out_channels = out_channels
        self.heads = heads
        self.dropout = dropout
        self.concat = concat

        self.lin = nn.Linear(in_channels, heads * out_channels, bias=False)
        self.att_src = nn.Parameter(torch.empty(heads, out_channels))
        self.att_dst = nn.Parameter(torch.empty(heads, out_channels))
        self.bias = nn.Parameter(torch.empty(heads * out_channels if concat else out_channels))
        self.reset_parameters()

    def reset_parameters(self):
        nn.init.xavier_uniform_(self.lin.weight)
        nn.init.xavier_uniform_(self.att_src)
        nn.init.xavier_uniform_(self.att_dst)
        nn.init.zeros_(self.bias)

    def forward(self, x, edge_index):
        n = x.shape[0]
        device = x.device
        loops = torch.arange(n, device=device, dtype=torch.long)
        self_edges = torch.stack([loops, loops], dim=0)
        edge_index = torch.cat([edge_index.to(device), self_edges], dim=1)
        src, dst = edge_index[0], edge_index[1]

        h = self.lin(x).view(n, self.heads, self.out_channels)
        score = (h[src] * self.att_src).sum(dim=-1) + (h[dst] * self.att_dst).sum(dim=-1)
        score = F.leaky_relu(score, negative_slope=0.2)

        dst_index = dst.unsqueeze(1).expand(-1, self.heads)
        max_score = torch.full(
            (n, self.heads), -torch.inf, device=device, dtype=score.dtype
        )
        max_score.scatter_reduce_(0, dst_index, score, reduce="amax", include_self=True)

        exp_score = torch.exp(score - max_score[dst].clamp(min=-1e9))
        denom = torch.zeros(n, self.heads, device=device, dtype=score.dtype)
        denom.scatter_add_(0, dst_index, exp_score)

        alpha = exp_score / denom[dst].clamp_min(1e-12)
        alpha = F.dropout(alpha, p=self.dropout, training=self.training)

        messages = alpha.unsqueeze(-1) * h[src]
        out = torch.zeros(n, self.heads, self.out_channels, device=device, dtype=x.dtype)
        out.scatter_add_(
            0,
            dst.view(-1, 1, 1).expand(-1, self.heads, self.out_channels),
            messages,
        )

        if self.concat:
            out = out.reshape(n, self.heads * self.out_channels)
        else:
            out = out.mean(dim=1)
        return out + self.bias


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

        conv_cls = GATConv if HAS_TORCH_GEOMETRIC else DenseGATConv

        self.gat1 = conv_cls(
            in_channels, hidden_channels, heads=heads,
            dropout=dropout, concat=True
        )
        self.gat2 = conv_cls(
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

    invalid_neg = torch.zeros((N, N), dtype=torch.bool, device=device)
    invalid_neg[pos_src, pos_dst] = True
    node_ids = torch.arange(N, dtype=torch.long, device=device)
    invalid_neg[node_ids, node_ids] = True

    criterion = torch.nn.BCEWithLogitsLoss()

    model.train()
    for epoch in range(epochs):
        optimizer.zero_grad()

        z = model(data.x, data.edge_index)
        z = F.normalize(z, dim=-1)

        pos_sim = (z[pos_src] * z[pos_dst]).sum(dim=-1)
        pos_label = torch.ones_like(pos_sim, device=device)

        neg_src = pos_src.repeat(neg_ratio)
        valid_neg = (~invalid_neg[neg_src]).float()
        neg_dst = torch.multinomial(valid_neg, num_samples=1).squeeze(1)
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
    """DEPRECATED -- historical sparse-term builder.  Not on the frozen path.

    Two defects made it unsuitable as a specification: it takes a plain inner product, so
    un-normalised embeddings saturate against the [0, 1] clip and the threshold becomes
    inert; and ``topk_sparse`` breaks ties through ``numpy.argpartition`` internals, so the
    result depends on gene order and is not symmetric.  The frozen pipeline uses
    ``agents.dewr_agent.sparse_semantic.build_sparse_semantic_similarity`` instead, which
    L2-normalises first, breaks ties on the gene identifier, and symmetrises by union.

    Retained so the historical configuration can be reproduced for comparison.
    """
    sim = refined_embeddings @ refined_embeddings.T
    sim = np.clip(sim, 0, 1)
    np.fill_diagonal(sim, 0.0)
    sim[sim < threshold] = 0.0
    return topk_sparse(sim, k=topk)
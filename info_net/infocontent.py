"""
Information content of a network.

Definition (as specified)
-------------------------
1. Compute the eigenvector-centrality vector  c = (c_1, ..., c_n)  over the nodes.
2. Turn it into a probability distribution        p_i = c_i / sum_j c_j.
3. Shannon entropy of that distribution           H(p) = - sum_i p_i log p_i.
4. Maximum possible entropy is the uniform one     H_max = log n   (p_i = 1/n).
5. Information content (normalised entropy)        IC = H(p) / H_max  in [0, 1].

Interpretation
--------------
* IC = 1.0  -> centrality is spread perfectly evenly across all nodes
              (homogeneous / vertex-transitive structure, e.g. a cycle or
              complete graph). Maximum "disorder".
* IC -> 0   -> centrality is concentrated on a few hub nodes
              (strongly hierarchical structure, e.g. a star).
Note IC is independent of the logarithm base, because the base cancels between
H and H_max, so `log` below is natural log throughout.

Robustness
----------
Eigenvector centrality is only well defined (Perron-Frobenius: a unique
non-negative dominant eigenvector) on a connected graph. For disconnected
graphs we default to computing it on the largest connected component, which is
the standard convention. Set `on_largest_component=False` to instead use the
leading eigenvector of the whole adjacency matrix (nodes outside the dominant
component then receive ~0 probability and lower the IC).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Optional

import numpy as np
import networkx as nx
import scipy.sparse.linalg as sla


def leading_eigenvector_centrality(
    G: nx.Graph,
    on_largest_component: bool = True,
) -> Dict[object, float]:
    """Non-negative leading-eigenvector centrality, computed via the adjacency
    spectrum (more robust than power iteration). Returns {node: centrality}.

    The graph is treated as undirected and unweighted-or-weighted according to
    the 'weight' edge attribute if present. Centralities are L2-normalised
    (their sign is fixed to be non-negative, per Perron-Frobenius).
    """
    H = G.to_undirected() if G.is_directed() else G

    if H.number_of_nodes() == 0:
        return {}

    if on_largest_component and not nx.is_connected(H) and H.number_of_nodes() > 0:
        comp = max(nx.connected_components(H), key=len)
        H = H.subgraph(comp)

    nodes = list(H.nodes())
    n = len(nodes)
    if n == 1:
        return {nodes[0]: 1.0}

    weight = "weight" if nx.is_weighted(H) else None
    A = nx.to_scipy_sparse_array(H, nodelist=nodes, weight=weight, dtype=float)
    A = (A + A.T) * 0.5  # enforce exact symmetry

    # Leading (largest algebraic) eigenpair of a symmetric matrix.
    try:
        if n > 3:
            vals, vecs = sla.eigsh(A, k=1, which="LA")
            vec = np.asarray(vecs[:, 0]).ravel()
        else:
            raise ValueError("use dense")
    except Exception:
        dense = A.toarray()
        vals, vecs = np.linalg.eigh(dense)
        vec = vecs[:, int(np.argmax(vals))]

    vec = np.abs(vec)  # Perron eigenvector is non-negative
    norm = np.linalg.norm(vec)
    if norm > 0:
        vec = vec / norm
    return {node: float(v) for node, v in zip(nodes, vec)}


def distribution_from_centrality(centrality: Dict[object, float]) -> np.ndarray:
    """Normalise a centrality dict into a probability vector that sums to 1."""
    vals = np.array([max(0.0, v) for v in centrality.values()], dtype=float)
    total = vals.sum()
    if total <= 0:
        # degenerate (all zero) -> treat as uniform
        if len(vals) == 0:
            return vals
        return np.full(len(vals), 1.0 / len(vals))
    return vals / total


def shannon_entropy(p: np.ndarray) -> float:
    """H(p) = - sum p_i ln p_i, using the 0*ln0 = 0 convention."""
    p = np.asarray(p, dtype=float)
    nz = p[p > 0]
    if nz.size == 0:
        return 0.0
    return float(-np.sum(nz * np.log(nz)))


@dataclass
class ICResult:
    n_nodes: int            # nodes the distribution is defined over
    n_edges: int            # edges in the (sub)graph used
    entropy: float          # H(p)  (nats)
    max_entropy: float      # ln(n_nodes)
    information_content: float  # IC = H / H_max in [0, 1]
    used_largest_component: bool
    full_n_nodes: int       # nodes in the original graph (before LCC restriction)

    def as_dict(self):
        return asdict(self)


def information_content(
    G: nx.Graph,
    on_largest_component: bool = True,
) -> ICResult:
    """Compute the normalised eigenvector-centrality entropy of a graph."""
    full_n = G.number_of_nodes()
    cent = leading_eigenvector_centrality(G, on_largest_component=on_largest_component)
    n = len(cent)

    if n == 0:
        return ICResult(0, 0, 0.0, 0.0, float("nan"), on_largest_component, full_n)
    if n == 1:
        # ln(1) = 0 -> IC undefined; report NaN, entropy 0.
        return ICResult(1, G.number_of_edges(), 0.0, 0.0, float("nan"),
                        on_largest_component, full_n)

    p = distribution_from_centrality(cent)
    H = shannon_entropy(p)
    Hmax = np.log(n)
    ic = H / Hmax if Hmax > 0 else float("nan")

    # edges within the node set we used
    used_nodes = set(cent.keys())
    sub = G.subgraph(used_nodes)
    return ICResult(
        n_nodes=n,
        n_edges=sub.number_of_edges(),
        entropy=H,
        max_entropy=float(Hmax),
        information_content=float(ic),
        used_largest_component=on_largest_component,
        full_n_nodes=full_n,
    )

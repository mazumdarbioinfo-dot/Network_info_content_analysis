"""
Synergy analysis between two organism networks.

The pipeline computes, for organisms A and B:

    IC_A         information content of A alone
    IC_B         information content of B alone
    IC_AB        information content of the *union* network (shared metabolites
                 merge -> emergent cross-organism connectivity)
    IC_disjoint  the "no-interaction" null: each organism keeps its own
                 internal centrality distribution and the two simply coexist
                 side by side. For distributions on disjoint supports this has
                 a closed form,
                     H_dis = w_A·H_A + w_B·H_B + H(w_A, w_B),
                     w_A = n_A/(n_A+n_B),  IC_disjoint = H_dis / ln(n_A+n_B),
                 which (unlike running eigenvector centrality on a literally
                 disconnected graph, where the dominant eigenvector collapses
                 onto a single component) does not degenerate.

and several **non-additivity** scores. There is no single canonical definition
of network synergy, so all of them are reported and the primary one is
configurable. Read them as hypothesis-generating structural signals, not as
proven biological synergy -- a positive score flags a pair whose combined
network is structurally *more* than the sum of its parts and is worth
follow-up (e.g. cross-feeding / metabolic complementarity), and the sign
should be interpreted alongside the overlap statistics.

    delta_vs_disjoint = IC_AB - IC_disjoint
        Holds both reaction repertoires fixed and isolates the effect of
        letting them share a metabolite vocabulary. The cleanest "interaction"
        term and the default primary score.

    delta_vs_wmean    = IC_AB - (n_A·IC_A + n_B·IC_B)/(n_A+n_B)
        Combined IC vs the size-weighted average of the parts.

    delta_vs_mean     = IC_AB - mean(IC_A, IC_B)
    delta_vs_max      = IC_AB - max(IC_A, IC_B)
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Sequence, Tuple

import networkx as nx

from .infocontent import information_content
from .kegg_client import KeggClient
from . import network as net

PRIMARY_METRIC = "delta_vs_disjoint"


@dataclass
class SynergyResult:
    org_A: str
    org_B: str
    node_type: str
    ic_A: float
    ic_B: float
    ic_AB: float
    ic_disjoint: float
    n_A: int
    n_B: int
    n_AB: int
    shared_nodes: int
    node_jaccard: float
    # synergy scores
    delta_vs_disjoint: float
    delta_vs_wmean: float
    delta_vs_mean: float
    delta_vs_max: float

    def primary(self, metric: str = PRIMARY_METRIC) -> float:
        return getattr(self, metric)

    def as_dict(self) -> Dict:
        return asdict(self)


def synergy_scores(
    GA: nx.Graph,
    GB: nx.Graph,
    rA: "object",
    rB: "object",
    org_A: str = "A",
    org_B: str = "B",
    node_type: str = "metabolite",
    on_largest_component: bool = True,
) -> SynergyResult:
    """Build the SynergyResult given the two graphs and their *precomputed*
    per-organism ICResults (rA, rB). Only the union IC is computed here, so the
    pairwise matrix can reuse each organism's IC across all its pairs."""
    import numpy as np
    GAB = net.combine(GA, GB)
    ic_A, ic_B = rA.information_content, rB.information_content
    ic_AB = information_content(GAB, on_largest_component).information_content

    na_u, nb_u = rA.n_nodes, rB.n_nodes
    if na_u >= 1 and nb_u >= 1 and (na_u + nb_u) > 1:
        wA = na_u / (na_u + nb_u)
        wB = nb_u / (na_u + nb_u)
        Hw = -(wA * np.log(wA) + wB * np.log(wB)) if 0 < wA < 1 else 0.0
        H_dis = wA * rA.entropy + wB * rB.entropy + Hw
        ic_dis = H_dis / np.log(na_u + nb_u)
    else:
        ic_dis = float("nan")

    ov = net.overlap_stats(GA, GB)
    nA, nB = ov["n_nodes_A"], ov["n_nodes_B"]
    wmean = (nA * ic_A + nB * ic_B) / (nA + nB) if (nA + nB) else float("nan")
    mean = (ic_A + ic_B) / 2.0
    mx = max(ic_A, ic_B)

    return SynergyResult(
        org_A=org_A, org_B=org_B, node_type=node_type,
        ic_A=ic_A, ic_B=ic_B, ic_AB=ic_AB, ic_disjoint=ic_dis,
        n_A=nA, n_B=nB, n_AB=GAB.number_of_nodes(),
        shared_nodes=ov["shared_nodes"], node_jaccard=ov["node_jaccard"],
        delta_vs_disjoint=ic_AB - ic_dis,
        delta_vs_wmean=ic_AB - wmean,
        delta_vs_mean=ic_AB - mean,
        delta_vs_max=ic_AB - mx,
    )


def analyze_graph_pair(
    GA: nx.Graph,
    GB: nx.Graph,
    org_A: str = "A",
    org_B: str = "B",
    node_type: str = "metabolite",
    on_largest_component: bool = True,
) -> SynergyResult:
    """Synergy from two pre-built graphs (no network calls)."""
    rA = information_content(GA, on_largest_component)
    rB = information_content(GB, on_largest_component)
    return synergy_scores(GA, GB, rA, rB, org_A, org_B, node_type,
                          on_largest_component)


def analyze_pair(
    client: KeggClient,
    org_A: str,
    org_B: str,
    node_type: str = "metabolite",
    max_pathways: Optional[int] = None,
    weighted: bool = True,
    on_largest_component: bool = True,
    relations=net.KO_RELATIONS,
    _graph_cache: Optional[Dict[str, nx.Graph]] = None,
) -> SynergyResult:
    """Fetch both organisms from KEGG and analyze. Pass a dict as _graph_cache
    to reuse graphs across many pairs."""
    def _graph(org: str) -> nx.Graph:
        if _graph_cache is not None and org in _graph_cache:
            return _graph_cache[org]
        g = net.organism_graph(client, org, node_type=node_type,
                               weighted=weighted, max_pathways=max_pathways,
                               relations=relations)
        if _graph_cache is not None:
            _graph_cache[org] = g
        return g

    GA, GB = _graph(org_A), _graph(org_B)
    return analyze_graph_pair(GA, GB, org_A, org_B, node_type, on_largest_component)


def rank_pairs(
    client: KeggClient,
    organisms: Sequence[str],
    node_type: str = "metabolite",
    metric: str = PRIMARY_METRIC,
    max_pathways: Optional[int] = None,
    weighted: bool = True,
    on_largest_component: bool = True,
    relations=net.KO_RELATIONS,
) -> List[SynergyResult]:
    """Analyze every unordered pair among `organisms`, ranked by `metric` desc.
    Each organism graph is built once and reused."""
    cache: Dict[str, nx.Graph] = {}
    results: List[SynergyResult] = []
    orgs = list(organisms)
    for i in range(len(orgs)):
        for j in range(i + 1, len(orgs)):
            results.append(analyze_pair(
                client, orgs[i], orgs[j], node_type=node_type,
                max_pathways=max_pathways, weighted=weighted,
                on_largest_component=on_largest_component, relations=relations,
                _graph_cache=cache,
            ))
    results.sort(key=lambda r: r.primary(metric), reverse=True)
    return results

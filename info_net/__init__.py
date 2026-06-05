"""Network information content for KEGG organism networks.

Quick start
-----------
    from info_net import KeggClient, analyze_pair, information_content, organism_graph

    kc = KeggClient()
    res = analyze_pair(kc, "buc", "eco", node_type="metabolite")
    print(res.as_dict())
"""
from .infocontent import (
    information_content,
    ICResult,
    leading_eigenvector_centrality,
    shannon_entropy,
)
from .kegg_client import KeggClient
from .network import (
    organism_graph,
    organism_reactions,
    build_metabolite_graph,
    build_reaction_graph,
    build_ko_graph,
    build_ko_projection,
    combined_ko_projection,
    KoMaps,
    KO_RELATIONS,
    DEFAULT_RELATION_WEIGHTS,
    DEFAULT_PATHWAY_EXCLUDE,
    combine,
    disjoint_union,
    overlap_stats,
    parse_kgml,
    DEFAULT_CURRENCY,
)
from .local_data import LocalKeggData
from .synergy import (
    analyze_pair,
    analyze_graph_pair,
    synergy_scores,
    rank_pairs,
    SynergyResult,
    synergy_scores,
    PRIMARY_METRIC,
)

__all__ = [
    "information_content", "ICResult", "leading_eigenvector_centrality",
    "shannon_entropy", "KeggClient", "organism_graph", "organism_reactions",
    "build_metabolite_graph", "build_reaction_graph", "build_ko_graph",
    "build_ko_projection", "combined_ko_projection", "KoMaps", "KO_RELATIONS",
    "DEFAULT_RELATION_WEIGHTS", "DEFAULT_PATHWAY_EXCLUDE", "combine",
    "disjoint_union", "overlap_stats", "parse_kgml", "DEFAULT_CURRENCY",
    "analyze_pair", "analyze_graph_pair", "synergy_scores", "LocalKeggData", "rank_pairs",
    "SynergyResult", "PRIMARY_METRIC",
]
__version__ = "1.0.0"

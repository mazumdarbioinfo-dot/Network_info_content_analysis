"""
Build organism networks from KEGG pathway KGML, and combine them.

Node identity must be organism-independent for "organism A + organism B" to
mean anything, so nodes are KEGG **compounds** (Cxxxxx) or **reactions**
(rn:Rxxxxx) -- both universal -- never organism-specific gene ids. An organism
is then defined by *which* reaction edges it contributes over that shared
vocabulary.

Network types
-------------
metabolite : nodes = compounds; an undirected edge links two compounds if a
             reaction the organism encodes has one as substrate and the other
             as product. (default)
reaction   : nodes = reactions; an undirected edge links two reactions that
             share at least one compound.

Combining A and B is a graph union (`combine`): shared compounds/reactions
merge, and emergent connectivity appears wherever A-only and B-only nodes are
bridged by a shared metabolite. `disjoint_union` relabels B so nothing is
shared -- a null "no-interaction" baseline used by the synergy module.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set, Tuple

import networkx as nx

from .kegg_client import KeggClient

# Ubiquitous cofactors / currency metabolites. Left in, these hubs touch nearly
# every reaction and swamp the centrality vector, so they are removed by
# default for metabolite graphs. Edit freely or pass currency=set() to keep all.
DEFAULT_CURRENCY: Set[str] = {
    "C00001",  # H2O
    "C00002", "C00008", "C00020",        # ATP, ADP, AMP
    "C00003", "C00004",                  # NAD+, NADH
    "C00005", "C00006",                  # NADPH, NADP+
    "C00007",                            # O2
    "C00009", "C00013",                  # phosphate, diphosphate
    "C00010",                            # CoA
    "C00011",                            # CO2
    "C00014",                            # NH3
    "C00016",                            # FAD
    "C00080",                            # H+
}


@dataclass
class Reaction:
    rid: str                      # rn:Rxxxxx (may be space-joined; first kept)
    substrates: List[str] = field(default_factory=list)  # Cxxxxx
    products: List[str] = field(default_factory=list)


def parse_kgml(kgml_text: str) -> List[Reaction]:
    """Extract reactions (substrate/product compound ids) from one KGML doc."""
    if not kgml_text or "<pathway" not in kgml_text:
        return []
    try:
        root = ET.fromstring(kgml_text)
    except ET.ParseError:
        return []

    reactions: List[Reaction] = []
    for rxn in root.findall("reaction"):
        name = rxn.get("name", "")
        rid = name.split()[0] if name else (rxn.get("id") or "")
        subs, prods = [], []
        for s in rxn.findall("substrate"):
            cid = _cpd(s.get("name", ""))
            if cid:
                subs.append(cid)
        for p in rxn.findall("product"):
            cid = _cpd(p.get("name", ""))
            if cid:
                prods.append(cid)
        if subs or prods:
            reactions.append(Reaction(rid=rid, substrates=subs, products=prods))
    return reactions


def _cpd(name: str) -> Optional[str]:
    """Pull the first 'Cxxxxx' compound id from a KGML name attribute."""
    for tok in name.split():
        if tok.startswith("cpd:"):
            return tok[4:]
        if tok.startswith("C") and tok[1:].isdigit():
            return tok
    return None


# --------------------------------------------------------------------------
# graph builders
# --------------------------------------------------------------------------
def build_metabolite_graph(
    reactions: Iterable[Reaction],
    currency: Optional[Set[str]] = None,
    weighted: bool = True,
) -> nx.Graph:
    """Compound-compound graph: substrate -- product for each reaction."""
    if currency is None:
        currency = DEFAULT_CURRENCY
    G = nx.Graph()
    for rxn in reactions:
        subs = [c for c in rxn.substrates if c not in currency]
        prods = [c for c in rxn.products if c not in currency]
        for s in subs:
            for p in prods:
                if s == p:
                    continue
                if weighted and G.has_edge(s, p):
                    G[s][p]["weight"] += 1.0
                else:
                    G.add_edge(s, p, weight=1.0)
    return G


def build_reaction_graph(
    reactions: Iterable[Reaction],
    currency: Optional[Set[str]] = None,
    weighted: bool = True,
) -> nx.Graph:
    """Reaction-reaction graph: link reactions sharing a (non-currency) compound."""
    if currency is None:
        currency = DEFAULT_CURRENCY
    reactions = [r for r in reactions if r.rid]
    cpd_to_rxns: Dict[str, Set[str]] = {}
    for r in reactions:
        for c in set(r.substrates) | set(r.products):
            if c in currency:
                continue
            cpd_to_rxns.setdefault(c, set()).add(r.rid)
    G = nx.Graph()
    G.add_nodes_from(r.rid for r in reactions)
    for rxns in cpd_to_rxns.values():
        rl = sorted(rxns)
        for i in range(len(rl)):
            for j in range(i + 1, len(rl)):
                a, b = rl[i], rl[j]
                if weighted and G.has_edge(a, b):
                    G[a][b]["weight"] += 1.0
                else:
                    G.add_edge(a, b, weight=1.0)
    return G


BUILDERS = {"metabolite": build_metabolite_graph, "reaction": build_reaction_graph}


# --------------------------------------------------------------------------
# KO-based functional graphs (KO-Reaction, KO-Pathway, KO-EC mappings)
# --------------------------------------------------------------------------
from .kegg_client import _OVERVIEW_MAPS as DEFAULT_PATHWAY_EXCLUDE  # noqa: E402

KO_RELATIONS = ("reaction", "pathway", "ec")
# In the KO-KO projection, sharing a reaction or an EC number is a tighter
# functional link than co-membership in a (broad) pathway, so pathway edges
# are down-weighted by default. Override via relation_weights.
DEFAULT_RELATION_WEIGHTS = {"reaction": 1.0, "ec": 1.0, "pathway": 0.25}


@dataclass
class KoMaps:
    """The three organism-independent KO mappings used to build KO graphs."""
    reaction: Dict[str, Set[str]]   # KO -> {Rxxxxx}
    pathway: Dict[str, Set[str]]    # KO -> {00010, ...}
    enzyme: Dict[str, Set[str]]     # KO -> {1.1.1.1, ...}

    @classmethod
    def load(cls, client: KeggClient) -> "KoMaps":
        return cls(reaction=client.ko_reaction_map(),
                   pathway=client.ko_pathway_map(),
                   enzyme=client.ko_enzyme_map())

    def targets(self, ko: str, relation: str,
                pathway_exclude: Set[str]) -> Set[str]:
        if relation == "reaction":
            return self.reaction.get(ko, set())
        if relation == "ec":
            return self.enzyme.get(ko, set())
        if relation == "pathway":
            return {p for p in self.pathway.get(ko, set()) if p not in pathway_exclude}
        raise ValueError(relation)


_NTYPE_PREFIX = {"reaction": "rn:", "pathway": "path:", "ec": "ec:"}


def build_ko_graph(
    ko_set: Set[str],
    maps: KoMaps,
    relations: Iterable[str] = KO_RELATIONS,
    pathway_exclude: Optional[Set[str]] = None,
) -> nx.Graph:
    """Heterogeneous functional graph for a set of KOs.

    Nodes: the KOs plus the reaction / pathway / EC entities they map to
    (all organism-independent, so two organisms' graphs merge cleanly under
    `combine`). Edges: KO--reaction, KO--pathway, KO--EC for the chosen
    relations. Each node carries an `ntype` attribute in
    {ko, reaction, pathway, ec}.
    """
    if pathway_exclude is None:
        pathway_exclude = DEFAULT_PATHWAY_EXCLUDE
    relations = tuple(relations)
    G = nx.Graph()
    for ko in ko_set:
        kid = f"ko:{ko}"
        G.add_node(kid, ntype="ko")
        for rel in relations:
            pref = _NTYPE_PREFIX[rel]
            for tgt in maps.targets(ko, rel, pathway_exclude):
                tnode = f"{pref}{tgt}"
                G.add_node(tnode, ntype=rel)
                G.add_edge(kid, tnode, weight=1.0, relation=rel)
    return G


def build_ko_projection(
    ko_set: Set[str],
    maps: KoMaps,
    relations: Iterable[str] = KO_RELATIONS,
    relation_weights: Optional[Dict[str, float]] = None,
    pathway_exclude: Optional[Set[str]] = None,
) -> nx.Graph:
    """One-mode KO--KO projection: two KOs are linked when they share a
    reaction, pathway and/or EC; edge weight sums shared-target counts scaled
    by per-relation weights.

    NOTE: a projection does not compose under graph union, so for cross-organism
    synergy build it on the *combined* KO set (use `combined_ko_projection`),
    not by projecting each organism separately and merging.
    """
    if pathway_exclude is None:
        pathway_exclude = DEFAULT_PATHWAY_EXCLUDE
    if relation_weights is None:
        relation_weights = DEFAULT_RELATION_WEIGHTS
    relations = tuple(relations)

    G = nx.Graph()
    G.add_nodes_from(ko_set)
    for rel in relations:
        w = relation_weights.get(rel, 1.0)
        if w == 0:
            continue
        target_to_kos: Dict[str, Set[str]] = {}
        for ko in ko_set:
            for tgt in maps.targets(ko, rel, pathway_exclude):
                target_to_kos.setdefault(tgt, set()).add(ko)
        for kos in target_to_kos.values():
            kl = sorted(kos)
            for i in range(len(kl)):
                for j in range(i + 1, len(kl)):
                    a, b = kl[i], kl[j]
                    if G.has_edge(a, b):
                        G[a][b]["weight"] += w
                    else:
                        G.add_edge(a, b, weight=w)
    return G


def combined_ko_projection(ko_A: Set[str], ko_B: Set[str], maps: KoMaps,
                           **kw) -> nx.Graph:
    """KO--KO projection built on the union of two organisms' KO sets (the
    correct way to obtain cross-organism edges for projection-based synergy)."""
    return build_ko_projection(set(ko_A) | set(ko_B), maps, **kw)


def organism_reactions(
    client: KeggClient, org: str, max_pathways: Optional[int] = None
) -> List[Reaction]:
    """Fetch + parse all (or first max_pathways) pathway KGMLs for an organism."""
    pids = client.pathway_ids(org)
    if max_pathways is not None:
        pids = pids[:max_pathways]
    all_rxns: List[Reaction] = []
    for pid in pids:
        kgml = client.kgml(pid)
        if kgml:
            all_rxns.extend(parse_kgml(kgml))
    return all_rxns


def organism_graph(
    client: KeggClient,
    org: str,
    node_type: str = "metabolite",
    currency: Optional[Set[str]] = None,
    weighted: bool = True,
    max_pathways: Optional[int] = None,
    relations: Iterable[str] = KO_RELATIONS,
    ko_maps: Optional["KoMaps"] = None,
) -> nx.Graph:
    """End-to-end: organism code -> networkx graph.

    node_type:
      'metabolite' / 'reaction' -> built from organism pathway KGML.
      'ko'                       -> heterogeneous KO--Reaction/Pathway/EC graph
                                    built from KO mappings (uses `relations`).
    """
    if node_type == "ko":
        if ko_maps is None:
            ko_maps = KoMaps.load(client)
        ko_set = client.organism_kos(org)
        G = build_ko_graph(ko_set, ko_maps, relations=relations)
        G.graph["organism"] = org
        G.graph["node_type"] = "ko"
        G.graph["n_kos"] = len(ko_set)
        return G

    if node_type not in BUILDERS:
        raise ValueError(f"node_type must be 'ko' or one of {list(BUILDERS)}")
    rxns = organism_reactions(client, org, max_pathways=max_pathways)
    G = BUILDERS[node_type](rxns, currency=currency, weighted=weighted)
    G.graph["organism"] = org
    G.graph["node_type"] = node_type
    return G


# --------------------------------------------------------------------------
# combination
# --------------------------------------------------------------------------
def combine(GA: nx.Graph, GB: nx.Graph, weighted: bool = True) -> nx.Graph:
    """Union of nodes and edges (shared ids merge). Summed weights if weighted."""
    G = nx.Graph()
    for src in (GA, GB):
        for u, v, d in src.edges(data=True):
            w = d.get("weight", 1.0)
            if weighted and G.has_edge(u, v):
                G[u][v]["weight"] += w
            else:
                G.add_edge(u, v, weight=w)
        G.add_nodes_from(src.nodes())
    G.graph["organism"] = f"{GA.graph.get('organism','A')}+{GB.graph.get('organism','B')}"
    return G


def disjoint_union(GA: nx.Graph, GB: nx.Graph) -> nx.Graph:
    """Null 'no-interaction' baseline: same two graphs but sharing nothing."""
    H = nx.disjoint_union(GA, GB)
    H.graph["organism"] = "disjoint(A,B)"
    return H


def overlap_stats(GA: nx.Graph, GB: nx.Graph) -> Dict[str, float]:
    """Node/edge overlap between the two organism graphs."""
    va, vb = set(GA.nodes()), set(GB.nodes())
    ea = {frozenset(e) for e in GA.edges()}
    eb = {frozenset(e) for e in GB.edges()}
    shared_nodes = va & vb
    union_nodes = va | vb
    return {
        "n_nodes_A": len(va),
        "n_nodes_B": len(vb),
        "shared_nodes": len(shared_nodes),
        "node_jaccard": len(shared_nodes) / len(union_nodes) if union_nodes else 0.0,
        "n_edges_A": len(ea),
        "n_edges_B": len(eb),
        "shared_edges": len(ea & eb),
        "edge_jaccard": len(ea & eb) / len(ea | eb) if (ea | eb) else 0.0,
    }

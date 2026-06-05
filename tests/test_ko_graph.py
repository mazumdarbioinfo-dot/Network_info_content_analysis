"""KO graph builder tests using synthetic mappings (no network calls).

Run:  python tests/test_ko_graph.py
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from info_net.network import (
    KoMaps, build_ko_graph, build_ko_projection, combined_ko_projection, combine,
)

# Tiny synthetic universe:
#   K1, K2 share reaction R1
#   K2, K3 share pathway P1
#   K1, K3 share EC E1
MAPS = KoMaps(
    reaction={"K1": {"R1"}, "K2": {"R1"}, "K3": {"R9"}},
    pathway={"K1": {"00100"}, "K2": {"00200"}, "K3": {"00200"}},
    enzyme={"K1": {"1.1.1.1"}, "K2": {"2.2.2.2"}, "K3": {"1.1.1.1"}},
)
ALLK = {"K1", "K2", "K3"}


def test_hetero_node_types_and_edges():
    G = build_ko_graph(ALLK, MAPS)
    ntypes = {n: d["ntype"] for n, d in G.nodes(data=True)}
    assert ntypes["ko:K1"] == "ko"
    assert ntypes["rn:R1"] == "reaction"
    assert ntypes["path:00200"] == "pathway"
    assert ntypes["ec:1.1.1.1"] == "ec"
    # K1 and K2 both connect to reaction R1
    assert G.has_edge("ko:K1", "rn:R1") and G.has_edge("ko:K2", "rn:R1")
    # K1 and K3 both connect to EC 1.1.1.1
    assert G.has_edge("ko:K1", "ec:1.1.1.1") and G.has_edge("ko:K3", "ec:1.1.1.1")


def test_hetero_relations_toggle():
    G = build_ko_graph(ALLK, MAPS, relations=("reaction", "ec"))  # no pathway
    assert not any(d["ntype"] == "pathway" for _, d in G.nodes(data=True))
    G2 = build_ko_graph(ALLK, MAPS, relations=("pathway",))
    assert not any(d["ntype"] == "reaction" for _, d in G2.nodes(data=True))


def test_projection_edges_from_shared_targets():
    P = build_ko_projection(ALLK, MAPS, relation_weights={"reaction": 1, "pathway": 1, "ec": 1})
    assert P.has_edge("K1", "K2")   # shared reaction R1
    assert P.has_edge("K2", "K3")   # shared pathway 00200
    assert P.has_edge("K1", "K3")   # shared EC 1.1.1.1


def test_projection_weight_accumulates():
    # If two KOs shared BOTH a reaction and an EC, the weight would sum.
    maps = KoMaps(reaction={"A": {"R1"}, "B": {"R1"}},
                  pathway={}, enzyme={"A": {"E1"}, "B": {"E1"}})
    P = build_ko_projection({"A", "B"}, maps,
                            relation_weights={"reaction": 1.0, "ec": 1.0, "pathway": 1.0})
    assert P["A"]["B"]["weight"] == 2.0


def test_hetero_graphs_compose_under_union():
    # Two organisms sharing reaction R1 must become connected after combine().
    orgA = build_ko_graph({"K1"}, MAPS)   # K1 - R1, EC, pathway
    orgB = build_ko_graph({"K2"}, MAPS)   # K2 - R1, ...
    U = combine(orgA, orgB)
    assert U.has_node("ko:K1") and U.has_node("ko:K2")
    # both still attached to the shared reaction node -> one component
    assert U.has_edge("ko:K1", "rn:R1") and U.has_edge("ko:K2", "rn:R1")


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in fns:
        try:
            fn(); print(f"PASS  {fn.__name__}")
        except AssertionError as e:
            failed += 1; print(f"FAIL  {fn.__name__}: {e}")
    print(f"\n{len(fns)-failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)

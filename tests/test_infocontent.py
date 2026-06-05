"""Validate the IC math on graphs with analytically known centrality structure.

Run:  python -m pytest tests/ -q     (or)     python tests/test_infocontent.py
"""
import math
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import networkx as nx

from info_net.infocontent import (
    information_content,
    leading_eigenvector_centrality,
    shannon_entropy,
    distribution_from_centrality,
)


def _ic(G, **kw):
    return information_content(G, **kw).information_content


def test_cycle_is_maximal():
    # Vertex-transitive: every node identical -> uniform centrality -> IC == 1.
    for n in (4, 7, 20):
        assert abs(_ic(nx.cycle_graph(n)) - 1.0) < 1e-9


def test_complete_is_maximal():
    for n in (3, 5, 10):
        assert abs(_ic(nx.complete_graph(n)) - 1.0) < 1e-9


def test_star_is_concentrated():
    # Star: hub dominates -> IC strictly below a same-size cycle.
    G = nx.star_graph(10)            # 1 hub + 10 leaves = 11 nodes
    ic_star = _ic(G)
    ic_cycle = _ic(nx.cycle_graph(11))
    assert ic_star < ic_cycle
    assert 0.0 < ic_star < 1.0


def test_star_matches_closed_form():
    # Star K_{1,m}: hub centrality ∝ sqrt(m), each leaf ∝ 1.
    m = 8
    G = nx.star_graph(m)
    cent = leading_eigenvector_centrality(G)
    p = distribution_from_centrality(cent)
    H = shannon_entropy(p)
    ic = H / math.log(m + 1)

    hub = math.sqrt(m)
    raw = np.array([hub] + [1.0] * m)
    pe = raw / raw.sum()
    He = float(-np.sum(pe * np.log(pe)))
    ic_expected = He / math.log(m + 1)
    assert abs(ic - ic_expected) < 1e-6


def test_ic_in_unit_interval():
    rng = np.random.default_rng(0)
    for _ in range(15):
        G = nx.gnp_random_graph(25, 0.18, seed=int(rng.integers(1e6)))
        if G.number_of_edges() == 0:
            continue
        ic = _ic(G)
        assert -1e-9 <= ic <= 1.0 + 1e-9


def test_path_between_star_and_cycle():
    # A path is more even than a star, less even than a cycle of same size.
    n = 12
    assert _ic(nx.star_graph(n - 1)) < _ic(nx.path_graph(n)) < _ic(nx.cycle_graph(n))


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"PASS  {fn.__name__}")
        except AssertionError as e:
            failed += 1
            print(f"FAIL  {fn.__name__}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)

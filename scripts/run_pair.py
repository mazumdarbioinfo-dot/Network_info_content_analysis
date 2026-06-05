#!/usr/bin/env python3
"""
Compute network information content and pairwise synergy for KEGG organisms.

Examples
--------
  # one pair (metabolite network), limit pathways for a fast demo
  python scripts/run_pair.py buc eco --max-pathways 40

  # full networks, reaction-node graph
  python scripts/run_pair.py buc eco --node-type reaction

  # rank every pair among several organisms by the primary synergy score
  python scripts/run_pair.py buc eco bsu --max-pathways 40 --csv out.csv
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pandas as pd

from info_net import KeggClient, organism_graph
from info_net.infocontent import information_content
from info_net.synergy import analyze_pair, rank_pairs, PRIMARY_METRIC


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("organisms", nargs="+", help="KEGG organism codes, e.g. buc eco")
    ap.add_argument("--node-type", choices=["metabolite", "reaction", "ko"],
                    default="metabolite",
                    help="metabolite/reaction: from KGML; "
                         "ko: heterogeneous KO-Reaction/Pathway/EC graph")
    ap.add_argument("--relations", default="reaction,pathway,ec",
                    help="for --node-type ko: comma list of reaction,pathway,ec")
    ap.add_argument("--max-pathways", type=int, default=None,
                    help="limit pathways per organism (faster demos)")
    ap.add_argument("--metric", default=PRIMARY_METRIC,
                    help="synergy score used for ranking")
    ap.add_argument("--no-weight", action="store_true", help="ignore edge weights")
    ap.add_argument("--whole-graph", action="store_true",
                    help="centrality on whole graph, not just largest component")
    ap.add_argument("--cache-dir", default=None)
    ap.add_argument("--csv", default=None, help="write results to CSV")
    args = ap.parse_args()

    kc = KeggClient(cache_dir=args.cache_dir) if args.cache_dir else KeggClient()
    weighted = not args.no_weight
    lcc = not args.whole_graph
    relations = tuple(r.strip() for r in args.relations.split(",") if r.strip())

    # per-organism IC summary
    print("\n=== per-organism information content ===")
    rows = []
    for org in args.organisms:
        G = organism_graph(kc, org, node_type=args.node_type,
                           weighted=weighted, max_pathways=args.max_pathways,
                           relations=relations)
        ic = information_content(G, on_largest_component=lcc)
        rows.append({"organism": org, "n_nodes": ic.n_nodes,
                     "n_edges": ic.n_edges, "entropy": round(ic.entropy, 4),
                     "IC": round(ic.information_content, 4)})
    print(pd.DataFrame(rows).to_string(index=False))

    # pairwise synergy
    print(f"\n=== pairwise synergy (ranked by {args.metric}) ===")
    if len(args.organisms) == 2:
        res = [analyze_pair(kc, args.organisms[0], args.organisms[1],
                            node_type=args.node_type, max_pathways=args.max_pathways,
                            weighted=weighted, on_largest_component=lcc,
                            relations=relations)]
    else:
        res = rank_pairs(kc, args.organisms, node_type=args.node_type,
                         metric=args.metric, max_pathways=args.max_pathways,
                         weighted=weighted, on_largest_component=lcc,
                         relations=relations)

    df = pd.DataFrame([r.as_dict() for r in res])
    show = ["org_A", "org_B", "ic_A", "ic_B", "ic_AB", "ic_disjoint",
            "shared_nodes", "node_jaccard", "delta_vs_disjoint",
            "delta_vs_wmean", "delta_vs_mean", "delta_vs_max"]
    df_show = df[show].copy()
    for c in df_show.columns:
        if df_show[c].dtype.kind == "f":
            df_show[c] = df_show[c].round(4)
    print(df_show.to_string(index=False))

    if args.csv:
        df.to_csv(args.csv, index=False)
        print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()

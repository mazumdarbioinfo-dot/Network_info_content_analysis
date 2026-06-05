#!/usr/bin/env python3
"""
Generate pairwise network-interaction (synergy) data over many KEGG organisms.

Builds each organism's graph once, precomputes its information content once,
then iterates over all unordered pairs writing one CSV row per pair. The CSV is
appended incrementally and the run is **resumable**: re-running with the same
--out skips pairs already present, so a long matrix can be built across several
invocations.

Examples
--------
  # 100 random bacteria, KO graph, reproducible
  python scripts/interaction_matrix.py --n-random 100 --seed 42 \
         --node-type ko --out data/interaction_100.csv

  # an explicit organism list
  python scripts/interaction_matrix.py --orgs eco buc bsu lpl --out data/x.csv
"""
import argparse
import csv
import itertools
import os
import random
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from info_net import KeggClient, KoMaps, organism_graph
from info_net.local_data import LocalKeggData
from info_net.infocontent import information_content
from info_net.synergy import synergy_scores, SynergyResult

# Honour the knowledge-graph project's safety convention: never include
# permanently disqualified organisms, and skip obvious select-agent pathogens
# from a random draw. Extend as needed.
DISQUALIFIED_SUBSTR = [
    "peptostreptococcus anaerobius",          # KG project permanent DQ
    "bacillus anthracis", "yersinia pestis", "francisella tularensis",
    "burkholderia mallei", "burkholderia pseudomallei",
    "clostridium botulinum", "clostridioides botulinum",
    "brucella ", "coxiella burnetii", "rickettsia prowazekii",
]


def select_random_bacteria(kc: KeggClient, n: int, seed: int, domain: str):
    rows = (kc._get("https://rest.kegg.jp/list/organism") or "").splitlines()
    pool = []
    for r in rows:
        c = r.split("\t")
        if len(c) < 4:
            continue
        code, desc, lineage = c[1], c[2], c[3]
        if domain.lower() not in lineage.lower():
            continue
        if any(s in desc.lower() for s in DISQUALIFIED_SUBSTR):
            continue
        pool.append((code, desc))
    random.Random(seed).shuffle(pool)
    return pool[:n]


def load_done(path):
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            for row in csv.DictReader(f):
                done.add(frozenset((row["org_A"], row["org_B"])))
    return done


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--orgs", nargs="+", help="explicit KEGG organism codes")
    g.add_argument("--n-random", type=int, help="sample this many organisms")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--domain", default="Bacteria")
    ap.add_argument("--node-type", choices=["metabolite", "reaction", "ko"],
                    default="ko")
    ap.add_argument("--local", metavar="DATA_DIR", default=None,
                    help="use local KG-project exports in DATA_DIR "
                         "(ko_reaction.tsv + kegg_org_gene_ko_tsv.gz) instead of "
                         "the KEGG API; implies --node-type ko")
    ap.add_argument("--min-kos", type=int, default=300,
                    help="for --local --n-random: minimum KOs per organism")
    ap.add_argument("--out", required=True, help="output CSV (resumable)")
    ap.add_argument("--orglist-out", default=None,
                    help="write the chosen organism list + IC here")
    ap.add_argument("--max-seconds", type=float, default=None,
                    help="stop after ~this long (checkpointed; resume later)")
    args = ap.parse_args()

    if args.local:
        if args.node_type != "ko":
            ap.error("--local supports only --node-type ko (local export has "
                     "KO-Reaction; use the API for metabolite/reaction graphs)")
        _cache = (os.path.join(args.local, ".cache")
                  if os.access(args.local, os.W_OK) else os.path.abspath(".cache"))
        kc = LocalKeggData(os.path.join(args.local, "ko_reaction.tsv"),
                           os.path.join(args.local, "kegg_org_gene_ko_tsv.gz"),
                           cache_dir=_cache)
        if args.orgs:
            kc.load_org_kos(args.orgs)
            chosen = [(o, "") for o in args.orgs]
        else:
            chosen = [(o, "") for o in
                      kc.sample_organisms(args.n_random, seed=args.seed,
                                          min_kos=args.min_kos)]
    else:
        kc = KeggClient()
        if args.orgs:
            chosen = [(o, "") for o in args.orgs]
        else:
            chosen = select_random_bacteria(kc, args.n_random, args.seed, args.domain)
    codes = [c for c, _ in chosen]
    print(f"{len(codes)} organisms; {len(codes)*(len(codes)-1)//2} pairs; "
          f"node_type={args.node_type}")

    ko_maps = KoMaps.load(kc) if args.node_type == "ko" else None

    # build graphs + per-organism IC once
    graphs, icres, ic_rows = {}, {}, []
    t0 = time.time()
    for i, code in enumerate(codes, 1):
        G = organism_graph(kc, code, node_type=args.node_type, ko_maps=ko_maps)
        r = information_content(G)
        graphs[code] = G
        icres[code] = r
        ic_rows.append({"organism": code,
                        "desc": dict(chosen).get(code, ""),
                        "n_nodes": r.n_nodes, "n_edges": r.n_edges,
                        "IC": round(r.information_content, 5)})
        if i % 10 == 0 or i == len(codes):
            print(f"  built {i}/{len(codes)} graphs ({time.time()-t0:.0f}s)")

    if args.orglist_out:
        os.makedirs(os.path.dirname(args.orglist_out) or ".", exist_ok=True)
        with open(args.orglist_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(ic_rows[0].keys()))
            w.writeheader(); w.writerows(ic_rows)

    # pairwise, resumable
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    done = load_done(args.out)
    fields = list(SynergyResult.__annotations__.keys())
    new_file = not os.path.exists(args.out)
    fout = open(args.out, "a", newline="")
    writer = csv.DictWriter(fout, fieldnames=fields)
    if new_file:
        writer.writeheader()

    pairs = list(itertools.combinations(codes, 2))
    todo = [p for p in pairs if frozenset(p) not in done]
    print(f"{len(done)} pairs already done; {len(todo)} to compute")
    t1 = time.time()
    for k, (a, b) in enumerate(todo, 1):
        res = synergy_scores(graphs[a], graphs[b], icres[a], icres[b], a, b,
                             args.node_type)
        writer.writerow({f: getattr(res, f) for f in fields})
        if k % 25 == 0:
            fout.flush()
            rate = (time.time() - t1) / k
            print(f"  {k}/{len(todo)} pairs  ({rate:.2f}s/pair, "
                  f"eta {rate*(len(todo)-k)/60:.1f} min)")
        if args.max_seconds and (time.time() - t1) > args.max_seconds:
            print(f"  time budget hit at {k}/{len(todo)}; rerun to resume.")
            break
    fout.close()
    print(f"done; wrote {args.out}")


if __name__ == "__main__":
    main()

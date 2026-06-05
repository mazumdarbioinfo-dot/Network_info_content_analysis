"""
Local data adapter for the KEGG knowledge-graph project files.

`LocalKeggData` is a drop-in stand-in for `KeggClient` that reads from the
same TSV/gz exports used by the knowledge-graph project instead of calling the
KEGG REST API. It implements exactly the subset of the client interface that
`organism_graph(..., node_type="ko")` and the synergy pipeline rely on:

    organism_kos(org)   -> {KO ids}              (from org->gene->KO export)
    ko_reaction_map()   -> {KO -> {reactions}}   (from ko_reaction.tsv)
    ko_pathway_map()    -> {}   (not in the local export)
    ko_enzyme_map()     -> {}   (not in the local export)

so the resulting KO graph uses the **KO-Reaction** relation. (The local
ko_reaction.tsv already carries true `rn:` reaction ids, sidestepping the
unreliable bulk `link/reaction/ko` endpoint.)

Expected file formats (tab-separated)
-------------------------------------
ko_reaction.tsv          ko:K00001<TAB>rn:R00623
org_gene_ko (.tsv/.gz)    eco<TAB>eco:b0001<TAB>K08278
"""
from __future__ import annotations

import gzip
import pickle
import random
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set


def _open(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


class LocalKeggData:
    def __init__(
        self,
        ko_reaction_tsv: str,
        org_gene_ko_path: str,
        cache_dir: Optional[str] = None,
    ):
        self.ko_reaction_tsv = Path(ko_reaction_tsv)
        self.org_gene_ko_path = Path(org_gene_ko_path)
        self.cache_dir = Path(cache_dir) if cache_dir else self.ko_reaction_tsv.parent
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self._mem: dict = {}
        self._org_kos: Dict[str, Set[str]] = {}   # populated by load_org_kos()

    # ---- KoMaps interface --------------------------------------------------
    def ko_reaction_map(self) -> Dict[str, Set[str]]:
        if "rxn" in self._mem:
            return self._mem["rxn"]
        out: Dict[str, Set[str]] = {}
        with _open(self.ko_reaction_tsv) as fh:
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) != 2:
                    continue
                ko = parts[0].split(":")[-1]
                rn = parts[1].split(":")[-1]
                if ko and rn:
                    out.setdefault(ko, set()).add(rn)
        self._mem["rxn"] = out
        return out

    def ko_pathway_map(self) -> Dict[str, Set[str]]:
        return {}   # not available in the local export

    def ko_enzyme_map(self) -> Dict[str, Set[str]]:
        return {}   # not available in the local export

    def organism_kos(self, org: str) -> Set[str]:
        if org in self._org_kos:
            return self._org_kos[org]
        # fall back to a targeted streaming scan for a single organism
        self.load_org_kos([org])
        return self._org_kos.get(org, set())

    # ---- organism universe / bulk KO loading -------------------------------
    def list_organisms(self, use_cache: bool = True) -> List[str]:
        """Unique organism codes (column 1) from the org->gene->KO export."""
        cache = self.cache_dir / "organism_codes.pkl"
        if use_cache and cache.exists():
            return pickle.loads(cache.read_bytes())
        seen: Set[str] = set()
        with _open(self.org_gene_ko_path) as fh:
            for ln in fh:
                i = ln.find("\t")
                if i > 0:
                    seen.add(ln[:i])
        orgs = sorted(seen)
        cache.write_bytes(pickle.dumps(orgs))
        return orgs

    def load_org_kos(self, orgs: Iterable[str]) -> Dict[str, Set[str]]:
        """Stream the export once and build {org: {KO}} for the given orgs.
        Results are merged into the internal cache and returned."""
        want = set(orgs)
        todo = want - set(self._org_kos)
        if not todo:
            return {o: self._org_kos[o] for o in want}
        acc: Dict[str, Set[str]] = {o: set() for o in todo}
        with _open(self.org_gene_ko_path) as fh:
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                org = parts[0]
                if org in acc:
                    ko = parts[2].split(":")[-1]
                    if ko:
                        acc[org].add(ko)
        self._org_kos.update(acc)
        return {o: self._org_kos[o] for o in want}

    def sample_organisms(
        self,
        n: int,
        seed: int = 0,
        min_kos: int = 100,
        oversample: float = 1.6,
    ) -> List[str]:
        """Pick `n` random organisms that have at least `min_kos` KOs.
        Oversamples, loads KO sets in one pass, then keeps the qualifying ones."""
        rng = random.Random(seed)
        universe = self.list_organisms()
        pool = rng.sample(universe, min(len(universe), int(n * oversample) + n))
        self.load_org_kos(pool)
        ok = [o for o in pool if len(self._org_kos.get(o, ())) >= min_kos]
        return ok[:n]

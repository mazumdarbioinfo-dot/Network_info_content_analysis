"""
Minimal KEGG REST client with on-disk caching.

Mirrors the fetch conventions used elsewhere in the toolkit: a single `get()`
with a descriptive User-Agent, retries with backoff, and a polite delay between
live calls (KEGG's informal limit is ~3 requests/second). Every response is
cached to disk so re-runs cost zero network calls.

Endpoints used
--------------
  list/organism                      -> all KEGG organism codes
  list/pathway/<org>                 -> pathway ids for an organism
  get/<pathwayId>/kgml               -> KGML (XML) graph for one pathway
"""
from __future__ import annotations

import hashlib
import os
import time
from pathlib import Path
from typing import List, Optional, Tuple

import requests

KEGG = "https://rest.kegg.jp"
USER_AGENT = "network-information-content/1.0"
SLEEP_KEGG = 0.34          # ~3 req/s
DEFAULT_CACHE = Path(__file__).resolve().parent.parent / ".cache"


class KeggClient:
    def __init__(self, cache_dir: os.PathLike | str = DEFAULT_CACHE,
                 sleep: float = SLEEP_KEGG, timeout: int = 30):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.sleep = sleep
        self.timeout = timeout
        self._session = requests.Session()
        self._session.headers.update({"User-Agent": USER_AGENT})
        self._mem: dict = {}

    # ---- low level ---------------------------------------------------------
    def _cache_path(self, url: str) -> Path:
        h = hashlib.sha1(url.encode()).hexdigest()[:16]
        safe = url.replace(KEGG + "/", "").replace("/", "_").replace(":", "-")
        return self.cache_dir / f"{safe[:60]}__{h}.txt"

    def _get(self, url: str, tries: int = 3) -> Optional[str]:
        cp = self._cache_path(url)
        if cp.exists():
            return cp.read_text(encoding="utf-8")
        last = None
        for attempt in range(tries):
            try:
                r = self._session.get(url, timeout=self.timeout)
                if r.status_code == 200:
                    cp.write_text(r.text, encoding="utf-8")
                    time.sleep(self.sleep)
                    return r.text
                if r.status_code == 404:
                    cp.write_text("", encoding="utf-8")   # cache the miss
                    return ""
                time.sleep(1.5 * (attempt + 1))
            except requests.RequestException as e:
                last = e
                time.sleep(1.0 * (attempt + 1))
        if last:
            raise last
        return None

    # ---- typed helpers -----------------------------------------------------
    def organism_codes(self) -> List[Tuple[str, str]]:
        """Return list of (org_code, description)."""
        txt = self._get(f"{KEGG}/list/organism") or ""
        out = []
        for ln in txt.splitlines():
            parts = ln.split("\t")
            if len(parts) >= 3:
                out.append((parts[1], parts[2]))
        return out

    def organism_exists(self, org: str) -> bool:
        return any(code == org for code, _ in self.organism_codes())

    def pathway_ids(self, org: str) -> List[str]:
        """Pathway ids for an organism, e.g. ['eco00010', 'eco00020', ...]."""
        txt = self._get(f"{KEGG}/list/pathway/{org}") or ""
        ids = []
        for ln in txt.splitlines():
            if not ln.strip():
                continue
            pid = ln.split("\t")[0].replace("path:", "").strip()
            if pid:
                ids.append(pid)
        return ids

    def kgml(self, pathway_id: str) -> Optional[str]:
        """KGML (XML text) for a pathway id; '' if KEGG has no KGML for it."""
        return self._get(f"{KEGG}/get/{pathway_id}/kgml")

    # ---- KO mappings -------------------------------------------------------
    def organism_kos(self, org: str) -> "set[str]":
        """Set of KO ids (bare, e.g. 'K03495') encoded by an organism."""
        txt = self._get(f"{KEGG}/link/ko/{org}") or ""
        kos = set()
        for ln in txt.splitlines():
            parts = ln.split("\t")
            if len(parts) == 2 and parts[1].startswith("ko:"):
                kos.add(parts[1][3:])
        return kos

    def _bulk_ko_map(self, target_db: str, target_prefix: str,
                     normalize) -> "dict[str, set[str]]":
        """Generic KO -> {targets} from the bulk `link/<target_db>/ko` file."""
        txt = self._get(f"{KEGG}/link/{target_db}/ko") or ""
        out: "dict[str, set[str]]" = {}
        for ln in txt.splitlines():
            parts = ln.split("\t")
            if len(parts) != 2:
                continue
            ko, tgt = parts
            if not ko.startswith("ko:") or not tgt.startswith(target_prefix):
                continue
            val = normalize(tgt)
            if val:
                out.setdefault(ko[3:], set()).add(val)
        return out

    def ko_enzyme_map(self) -> "dict[str, set[str]]":
        """KO -> {EC numbers}. The bulk endpoint is correct for enzymes."""
        if "ec" not in self._mem:
            self._mem["ec"] = self._bulk_ko_map("enzyme", "ec:", lambda t: t[3:])
        return self._mem["ec"]

    def ko_pathway_map(self) -> "dict[str, set[str]]":
        """KO -> {pathway ids}. Collapses 'map00010'/'ko00010' to the canonical
        5-digit number '00010' so co-membership is namespace-independent."""
        if "pw" not in self._mem:
            def norm(t):
                s = t.split(":")[1]            # map00010 / ko00010
                return "".join(c for c in s if c.isdigit())
            self._mem["pw"] = self._bulk_ko_map("pathway", "path:", norm)
        return self._mem["pw"]

    def ko_reaction_map(self) -> "dict[str, set[str]]":
        """KO -> {reaction ids 'Rxxxxx'}.

        The bulk `link/reaction/ko` endpoint is unreliable (it returns reaction
        *classes*, rc:), so the true KO->reaction map is reconstructed by
        parsing the KO reference-pathway KGMLs, where 'ortholog' entries carry
        the KOs and link to rn: reactions. Built once and cached to JSON.
        """
        import json
        if "rxn" in self._mem:
            return self._mem["rxn"]
        cache = self.cache_dir / "ko_reaction_map.json"
        if cache.exists():
            raw = json.loads(cache.read_text())
            self._mem["rxn"] = {k: set(v) for k, v in raw.items()}
            return self._mem["rxn"]

        # which KO reference pathways to parse: metabolism maps only (others
        # carry no reactions), excluding giant overview maps.
        pw_txt = self._get(f"{KEGG}/link/pathway/ko") or ""
        ko_pathways = set()
        for ln in pw_txt.splitlines():
            parts = ln.split("\t")
            if len(parts) == 2 and parts[1].startswith("path:ko"):
                pid = parts[1].split(":")[1]                 # koXXXXX
                num = "".join(c for c in pid if c.isdigit())
                if num and num < "02000" and num not in _OVERVIEW_MAPS:
                    ko_pathways.add(pid)

        out: "dict[str, set[str]]" = {}
        for pid in sorted(ko_pathways):
            kgml = self.kgml(pid)
            for ko, rn in _parse_ko_reactions(kgml or ""):
                out.setdefault(ko, set()).add(rn)

        cache.write_text(json.dumps({k: sorted(v) for k, v in out.items()}))
        self._mem["rxn"] = out
        return out


# Giant "global/overview" maps that connect almost everything -> excluded from
# the KO->reaction reconstruction (they would otherwise add spurious hubs).
_OVERVIEW_MAPS = {"01100", "01110", "01120", "01200", "01210", "01212",
                  "01220", "01230", "01232", "01240", "01250"}


def _parse_ko_reactions(kgml_text: str):
    """Yield (KO_bare, reaction_bare) pairs from a KO reference-pathway KGML."""
    import xml.etree.ElementTree as ET
    if not kgml_text or "<pathway" not in kgml_text:
        return
    try:
        root = ET.fromstring(kgml_text)
    except ET.ParseError:
        return
    ortho = {e.get("id"): e.get("name", "")
             for e in root.findall("entry") if e.get("type") == "ortholog"}
    for rxn in root.findall("reaction"):
        rns = [x[3:] for x in rxn.get("name", "").split() if x.startswith("rn:")]
        kos = [x[3:] for x in ortho.get(rxn.get("id"), "").split()
               if x.startswith("ko:")]
        for k in kos:
            for r in rns:
                yield k, r

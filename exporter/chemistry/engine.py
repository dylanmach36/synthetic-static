"""Synthesis-problem engine.

Port of the graph-building logic that used to run on every Streamlit rerun
(app_pages/Synthesis.py). Behaviour is intended to match the original
edge-for-edge; see tests/test_engine.py. Differences are performance only:

* RDKit reaction results are memoised per (molecule, reaction), so each is
  computed once per process instead of once per widget interaction.
* Graphs / problem lists are cached per reaction-class selection.
* Self-loops (reaction did nothing) are not stored; they never affected paths.
"""
from __future__ import annotations

import base64
import json
import random
import threading
from collections import OrderedDict, deque
from dataclasses import dataclass
from typing import Iterable, Sequence

import networkx as nx
from rdkit import Chem, RDLogger

from .data import SEED_MOLECULES
from .reactions import REACTIONS

RDLogger.DisableLog("rdApp.*")  # RDKit logs a warning for every non-matching pattern

MAX_NODES = 5000
MAX_DEPTH = 3          # how many reaction steps from a seed molecule are expanded
MAX_PATH_STEPS = 7     # longest problem offered (slider maximum)
_MAX_EXHAUSTIVE_ITERATIONS = 100  # safety valve against a runaway SMARTS

REACTION_CLASSES: list[str] = sorted({r["type"] for r in REACTIONS.values()})
_CLASS_INDEX = {name: i for i, name in enumerate(REACTION_CLASSES)}

_FORBIDDEN = {
    name: [Chem.MolFromSmarts(s) for s in r["forbidden"]]
    for name, r in REACTIONS.items()
}


def canonicalize(smiles: str) -> str:
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), canonical=True)


def _exhaustive(mol, reaction):
    """Apply a reaction's patterns repeatedly until nothing changes."""
    current = Chem.Mol(mol)
    for _ in range(_MAX_EXHAUSTIVE_ITERATIONS):
        changed = False
        for rxn in reaction["rxn"]:
            results = rxn.RunReactants((current,))
            for products in results:
                try:
                    prod = products[0]
                    Chem.SanitizeMol(prod)
                    current = prod
                    changed = True
                    break
                except Exception:
                    continue
        if not changed:
            break
    return current


def _compute_products(smiles: str, name: str) -> tuple[str, ...]:
    reaction = REACTIONS[name]
    mol = Chem.MolFromSmiles(smiles)
    if any(mol.HasSubstructMatch(p) for p in _FORBIDDEN[name]):
        return ()

    if reaction["exhaustive"] == "yes":
        try:
            return (canonicalize(Chem.MolToSmiles(_exhaustive(mol, reaction))),)
        except Exception:
            return ()

    # Non-exhaustive: every distinct product becomes an edge. As in the
    # original, only the last pattern's matches are used (every such reaction
    # currently defines exactly one pattern).
    #
    # NOTE: the original page also ran a Zaitsev/Hofmann selection for
    # eliminations, but then fell through to this same loop, so *all*
    # regioisomeric alkenes were added anyway. "selectivity" is therefore not
    # enforced; this port preserves that behaviour.
    out: list[str] = []
    try:
        for products in reaction["rxn"][-1].RunReactants((mol,)):
            prod = products[0]
            Chem.SanitizeMol(prod)
            out.append(canonicalize(Chem.MolToSmiles(prod)))
    except Exception:
        pass  # keep products found before the failure, like the original
    return tuple(out)


@dataclass(frozen=True)
class ProblemBank:
    graph: nx.DiGraph
    paths_by_steps: dict[int, list[tuple[str, ...]]]


class SynthesisEngine:
    def __init__(self, max_cached_banks: int = 32):
        self._lock = threading.RLock()  # RDKit reactions are not guaranteed thread-safe
        self._products: dict[tuple[str, str], tuple[str, ...]] = {}
        self._banks: OrderedDict[frozenset[str], ProblemBank] = OrderedDict()
        self._max_banks = max_cached_banks

    # -- graph ---------------------------------------------------------
    def _products_of(self, smiles: str, name: str) -> tuple[str, ...]:
        key = (smiles, name)
        if key not in self._products:
            self._products[key] = _compute_products(smiles, name)
        return self._products[key]

    def _build_graph(self, allowed: frozenset[str]) -> nx.DiGraph:
        graph = nx.DiGraph()
        seen: set[str] = set()
        queue: deque[tuple[str, int]] = deque()
        for smi in SEED_MOLECULES:
            canon = canonicalize(smi)
            graph.add_node(canon)
            if canon not in seen:
                seen.add(canon)
                queue.append((canon, 0))

        while queue and len(seen) < MAX_NODES:
            reactant, depth = queue.popleft()
            if depth >= MAX_DEPTH:
                continue
            for name, reaction in REACTIONS.items():
                if reaction["type"] not in allowed:
                    continue
                for product in self._products_of(reactant, name):
                    if product == reactant:
                        continue
                    graph.add_edge(
                        reactant, product, reaction=name, reagent=reaction["reagent"]
                    )
                    if product not in seen:
                        seen.add(product)
                        queue.append((product, depth + 1))
        return graph

    def bank(self, classes: Iterable[str]) -> ProblemBank:
        key = frozenset(classes)
        with self._lock:
            if key in self._banks:
                self._banks.move_to_end(key)
                return self._banks[key]
            graph = self._build_graph(key)
            paths: dict[int, list[tuple[str, ...]]] = {
                k: [] for k in range(1, MAX_PATH_STEPS + 1)
            }
            for start in graph.nodes:
                for path in nx.single_source_shortest_path(
                    graph, start, cutoff=MAX_PATH_STEPS
                ).values():
                    if len(path) > 1:
                        paths[len(path) - 1].append(tuple(path))
            bank = ProblemBank(graph, paths)
            self._banks[key] = bank
            while len(self._banks) > self._max_banks:
                self._banks.popitem(last=False)
            return bank

    # -- problems ------------------------------------------------------
    def sample(
        self,
        classes: Sequence[str],
        min_steps: int,
        max_steps: int,
        rng: random.Random | None = None,
    ) -> tuple[int, tuple[str, ...] | None]:
        """Return (number of possible problems, one chosen uniformly at random)."""
        rng = rng or random
        bank = self.bank(classes)
        steps = range(min_steps, max_steps + 1)
        sizes = [len(bank.paths_by_steps[k]) for k in steps]
        total = sum(sizes)
        if total == 0:
            return 0, None
        r = rng.randrange(total)
        for k, n in zip(steps, sizes):
            if r < n:
                return total, bank.paths_by_steps[k][r]
            r -= n
        raise AssertionError("unreachable")

    def reagents_for(
        self, classes: Sequence[str], path: Sequence[str]
    ) -> list[str] | None:
        """Reagent for each step of `path`, or None if it isn't a real path."""
        graph = self.bank(classes).graph
        if len(path) < 2 or len(path) > MAX_PATH_STEPS + 1:
            return None
        reagents = []
        for a, b in zip(path, path[1:]):
            if not graph.has_edge(a, b):
                return None
            reagents.append(graph.edges[a, b]["reagent"])
        return reagents

    def warm_up(self) -> None:
        self.bank(REACTION_CLASSES)


# -- opaque problem ids (stateless: path + class selection) --------------
def encode_problem_id(path: Sequence[str], classes: Sequence[str]) -> str:
    mask = sum(1 << _CLASS_INDEX[c] for c in set(classes))
    raw = json.dumps({"p": list(path), "m": mask}, separators=(",", ":"))
    return base64.urlsafe_b64encode(raw.encode()).decode().rstrip("=")


def decode_problem_id(token: str) -> tuple[list[str], list[str]]:
    try:
        raw = base64.urlsafe_b64decode(token + "=" * (-len(token) % 4))
        data = json.loads(raw)
        path, mask = data["p"], int(data["m"])
        if not (isinstance(path, list) and all(isinstance(s, str) for s in path)):
            raise ValueError
        classes = [c for c, i in _CLASS_INDEX.items() if mask >> i & 1]
        if not classes:
            raise ValueError
        return path, classes
    except Exception as exc:
        raise ValueError("invalid problem id") from exc


engine = SynthesisEngine()

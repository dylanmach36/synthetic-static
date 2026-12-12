"""Reaction-graph engine (build time).

Port of the graph-building logic that used to run on every Streamlit rerun
(app_pages/Synthesis.py). RDKit reaction results are memoised per (molecule,
reaction), and graphs are cached per reaction-class selection. The website does
the problem picking in the browser (site/src/lib/engine.ts); this module builds
the graph it uses and the counts the browser engine is tested against.
Self-loops (a reaction that did nothing) are not stored.
"""
from __future__ import annotations

import threading
from collections import OrderedDict, deque
from dataclasses import dataclass
from typing import Iterable

import networkx as nx
from rdkit import Chem, RDLogger

from .data import SEED_MOLECULES
from .reactions import REACTIONS

RDLogger.DisableLog("rdApp.*")  # RDKit logs a warning for every non-matching pattern

MAX_NODES = 20000      # safety cap on molecules per graph (must match site/src/lib/engine.ts)
MAX_DEPTH = 3          # how many reaction steps from a seed molecule are expanded
MAX_PATH_STEPS = 7     # longest problem offered (slider maximum)
_MAX_EXHAUSTIVE_ITERATIONS = 100  # safety valve against a runaway SMARTS

REACTION_CLASSES: list[str] = sorted({r["type"] for r in REACTIONS.values()})

_FORBIDDEN = {
    name: [Chem.MolFromSmarts(s) for s in r["forbidden"]]
    for name, r in REACTIONS.items()
}


# Species that collapse immediately (to a carbonyl, with loss of HX/H2O), or that are outside the course,
# are never offered as products.
_UNSTABLE_PRODUCTS = [Chem.MolFromSmarts(x) for x in (
    "[CX4]([OX2H])[F,Cl,Br,I]",                       # alpha-halo alcohol
    "[CX4]([OX2H])[OX2H,SX2H,NX3H2,NX3H1]",           # gem-diol, hemithioacetal, hemiaminal
    "[CX3]=[CX3][OX2H]",                              # enol (tautomerises to a carbonyl)
    "[CX2]#[CX2][Cl,Br,I]",                           # haloalkyne
    "[CX2](=[CX3])=[CX3]",                            # allene (outside the course)
)]


def _is_unstable(smiles: str) -> bool:
    mol = Chem.MolFromSmiles(smiles)
    return any(mol.HasSubstructMatch(p) for p in _UNSTABLE_PRODUCTS)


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
            product = canonicalize(Chem.MolToSmiles(_exhaustive(mol, reaction)))
        except Exception:
            return ()
        return () if _is_unstable(product) else (product,)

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
            smi = canonicalize(Chem.MolToSmiles(prod))
            if not _is_unstable(smi):
                out.append(smi)
    except Exception:
        pass  # keep products found before the failure, like the original
    return tuple(out)


def reactions_in(classes: Iterable[str]) -> frozenset[str]:
    """Names of all reactions belonging to the given classes."""
    wanted = set(classes)
    return frozenset(name for name, r in REACTIONS.items() if r["type"] in wanted)


_AROMATIC = Chem.MolFromSmarts("a")
_aromatic_cache: dict[str, bool] = {}


def is_aromatic(smiles: str) -> bool:
    """Does the molecule contain an aromatic ring? (Aromatic rings are never destroyed by any reaction
    here, so a whole synthesis path is aromatic exactly when its starting molecule is.)"""
    if smiles not in _aromatic_cache:
        _aromatic_cache[smiles] = Chem.MolFromSmiles(smiles).HasSubstructMatch(_AROMATIC)
    return _aromatic_cache[smiles]


@dataclass(frozen=True)
class ProblemBank:
    graph: nx.DiGraph
    # counts[aromatic][k] = number of (start, end) pairs whose shortest path has exactly k steps
    counts: dict[bool, list[int]]

    def by_steps(self) -> list[int]:
        """Pairs per path length, k = 1..MAX_PATH_STEPS (aromatic and not combined)."""
        return [self.counts[False][k] + self.counts[True][k] for k in range(1, MAX_PATH_STEPS + 1)]


class SynthesisEngine:
    def __init__(self, max_cached_banks: int = 32):
        self._lock = threading.RLock()  # RDKit reactions are not guaranteed thread-safe
        self._products: dict[tuple[str, str], tuple[str, ...]] = {}
        self._banks: OrderedDict[frozenset[str], ProblemBank] = OrderedDict()
        self._max_banks = max_cached_banks

    def _products_of(self, smiles: str, name: str) -> tuple[str, ...]:
        key = (smiles, name)
        if key not in self._products:
            self._products[key] = _compute_products(smiles, name)
        return self._products[key]

    def _build_graph(self, allowed: frozenset[str]) -> nx.DiGraph:
        """Graph using only the reactions named in `allowed`."""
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
                if name not in allowed:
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

    def bank(self, reactions: Iterable[str]) -> ProblemBank:
        """Counts for a selection of reactions (by name). See reactions_in() for class selections."""
        key = frozenset(reactions)
        with self._lock:
            if key in self._banks:
                self._banks.move_to_end(key)
                return self._banks[key]
            graph = self._build_graph(key)
            counts = {False: [0] * (MAX_PATH_STEPS + 1), True: [0] * (MAX_PATH_STEPS + 1)}
            for start in graph.nodes:
                group = is_aromatic(start)
                for steps in nx.single_source_shortest_path_length(graph, start, cutoff=MAX_PATH_STEPS).values():
                    if steps >= 1:
                        counts[group][steps] += 1
            bank = ProblemBank(graph, counts)
            self._banks[key] = bank
            while len(self._banks) > self._max_banks:
                self._banks.popitem(last=False)
            return bank

    def warm_up(self) -> None:
        self.bank(REACTIONS)


engine = SynthesisEngine()

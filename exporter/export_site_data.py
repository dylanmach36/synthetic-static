"""Export everything the static site needs from the chemistry engine.

    python exporter/export_site_data.py

Writes (relative to the repository root):
    site/public/data/graph.json       reaction graph (molecule ids, reactions, expansions)
    site/public/data/molecules.json   one SVG drawing per molecule id
    site/src/lib/__fixtures__/expected_counts.json   numbers the JavaScript port is tested against
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from chemistry.data import SEED_MOLECULES  # noqa: E402
from chemistry.engine import MAX_PATH_STEPS, REACTION_CLASSES, SynthesisEngine, canonicalize  # noqa: E402
from chemistry.reactions import REACTIONS  # noqa: E402
from chemistry.render import mol_to_svg  # noqa: E402

ROOT = HERE.parent


def build(engine: SynthesisEngine | None = None) -> tuple[dict, list[str]]:
    """Return (graph dict, list of SVG strings aligned with graph['smiles'])."""
    engine = engine or SynthesisEngine()
    engine.warm_up()  # full class selection: expands every molecule any selection can reach

    smiles: list[str] = []
    ids: dict[str, int] = {}

    def mol_id(s: str) -> int:
        if s not in ids:
            ids[s] = len(smiles)
            smiles.append(s)
        return ids[s]

    seeds: list[int] = []
    for smi in SEED_MOLECULES:
        i = mol_id(canonicalize(smi))
        if i not in seeds:
            seeds.append(i)

    reaction_names = list(REACTIONS)
    rindex = {n: i for i, n in enumerate(reaction_names)}
    cindex = {c: i for i, c in enumerate(REACTION_CLASSES)}

    expansions: dict[int, list] = {}
    for (smi, name), prods in engine._products.items():  # memo filled while expanding
        prods = [p for p in prods if p != smi]
        if prods:
            expansions.setdefault(mol_id(smi), []).append([rindex[name], [mol_id(p) for p in prods]])
    for entry in expansions.values():
        entry.sort(key=lambda e: e[0])  # REACTIONS order, which decides "last reaction wins"

    graph = {
        "version": 1,
        "classes": REACTION_CLASSES,
        "reactions": [[n, cindex[REACTIONS[n]["type"]], REACTIONS[n]["reagent"]] for n in reaction_names],
        "smiles": smiles,
        "seeds": seeds,
        "expansions": {str(k): v for k, v in sorted(expansions.items())},
    }
    return graph, [mol_svg for mol_svg in (mol_to_svg(s, 300) for s in smiles)]


def expected_counts(engine: SynthesisEngine) -> list[dict]:
    rng = random.Random(20260)
    subsets = [list(REACTION_CLASSES)] + [[c] for c in REACTION_CLASSES]
    subsets += [rng.sample(REACTION_CLASSES, rng.randint(2, len(REACTION_CLASSES) - 1)) for _ in range(14)]
    out = []
    for sub in subsets:
        bank = engine.bank(sub)
        out.append({
            "classes": sorted(sub),
            "nodes": bank.graph.number_of_nodes(),
            "edges": bank.graph.number_of_edges(),
            "bySteps": [len(bank.paths_by_steps[k]) for k in range(1, MAX_PATH_STEPS + 1)],
        })
    return out


def dump(obj, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")


def main() -> None:
    engine = SynthesisEngine()
    graph, svgs = build(engine)
    dump(graph, ROOT / "site/public/data/graph.json")
    dump(svgs, ROOT / "site/public/data/molecules.json")
    dump(expected_counts(engine), ROOT / "site/src/lib/__fixtures__/expected_counts.json")
    print(f"{len(graph['smiles'])} molecules, {sum(len(v) for v in graph['expansions'].values())} expanded reactions")


if __name__ == "__main__":
    main()

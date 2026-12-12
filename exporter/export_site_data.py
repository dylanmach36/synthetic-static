"""Export everything the static site needs from the chemistry engine.

    python exporter/export_site_data.py

Writes (relative to the repository root):
    site/public/data/graph.json   reaction graph (molecule ids, reactions, expansions, drawing file names)
    site/public/mol/<name>.svg    one drawing per molecule, loaded by the browser only when shown

    python exporter/export_site_data.py --fixtures   additionally writes
    site/src/lib/__fixtures__/expected_counts.json, the numbers the JavaScript port is tested against
    (slow: it builds many graphs). These generated files are not committed; GitHub Actions makes them.
"""
from __future__ import annotations

import hashlib
import json
import random
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from chemistry.data import SEED_MOLECULES  # noqa: E402
from chemistry.engine import REACTION_CLASSES, SynthesisEngine, canonicalize, is_aromatic, reactions_in  # noqa: E402
from chemistry.reactions import REACTIONS  # noqa: E402
from chemistry.render import mol_to_svg  # noqa: E402

ROOT = HERE.parent


def svg_name(smiles: str) -> str:
    """Stable file name for a molecule drawing (same molecule -> same name on every build)."""
    return hashlib.sha1(smiles.encode()).hexdigest()[:12]


def build(engine: SynthesisEngine | None = None) -> dict:
    """Return the graph dict that becomes graph.json."""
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
        "files": [svg_name(m) for m in smiles],
        "aromatic": [1 if is_aromatic(m) else 0 for m in smiles],
        "seeds": seeds,
        "expansions": {str(k): v for k, v in sorted(expansions.items())},
    }
    assert len(set(graph["files"])) == len(smiles), "drawing file name collision"
    return graph


def expected_counts(engine: SynthesisEngine) -> list[dict]:
    """Selections (sets of reaction names) with the numbers the browser engine must reproduce."""
    rng = random.Random(20260)
    names = list(REACTIONS)
    selections: list[tuple[str, frozenset[str]]] = [("all reactions", frozenset(names))]
    selections += [(f"class {c}", reactions_in([c])) for c in REACTION_CLASSES]
    for _ in range(5):
        chosen = rng.sample(REACTION_CLASSES, rng.randint(2, len(REACTION_CLASSES) - 1))
        selections.append(("classes " + ", ".join(sorted(chosen)), reactions_in(chosen)))
    # individual reactions: everything except one or two, and random picks of various sizes
    for drop in ("Hydration", "Oxymercuration-Demercuration", "Nitration", "PCC"):
        selections.append((f"all except {drop}", frozenset(names) - {drop}))
    selections.append(("all except H3O+ and oxymercuration",
                       frozenset(names) - {"Hydration", "Oxymercuration-Demercuration"}))
    for size in (10, 25, 45, 70):
        selections.append((f"{size} random reactions", frozenset(rng.sample(names, size))))
    selections.append(("hydration, oxymercuration, hydroboration only",
                       frozenset({"Hydration", "Oxymercuration-Demercuration", "Hydroboration-Oxidation"})))

    out = []
    for label, chosen in selections:
        bank = engine.bank(chosen)
        out.append({
            "label": label,
            "reactions": sorted(chosen),
            "nodes": bank.graph.number_of_nodes(),
            "edges": bank.graph.number_of_edges(),
            "bySteps": bank.by_steps(),
            "aromaticBySteps": bank.counts[True][1:],
        })
    return out


def dump(obj, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")


def main() -> None:
    engine = SynthesisEngine()
    graph = build(engine)
    dump(graph, ROOT / "site/public/data/graph.json")

    mol_dir = ROOT / "site/public/mol"
    shutil.rmtree(mol_dir, ignore_errors=True)
    mol_dir.mkdir(parents=True)
    for smi, name in zip(graph["smiles"], graph["files"]):
        (mol_dir / f"{name}.svg").write_text(mol_to_svg(smi, 300), encoding="utf-8")
    print(f"{len(graph['smiles'])} molecules, {sum(len(v) for v in graph['expansions'].values())} expanded reactions")

    if "--fixtures" in sys.argv:
        dump(expected_counts(engine), ROOT / "site/src/lib/__fixtures__/expected_counts.json")
        print("wrote test fixtures")


if __name__ == "__main__":
    main()

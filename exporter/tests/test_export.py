import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from functools import lru_cache  # noqa: E402

from chemistry.render import mol_to_svg  # noqa: E402
from export_site_data import build  # noqa: E402


@lru_cache(maxsize=1)
def graph_once():
    return build()


def test_export_is_self_consistent():
    graph = graph_once()
    n = len(graph["smiles"])
    assert n > 1000 and len(set(graph["smiles"])) == n
    assert len(graph["aromatic"]) == n and set(graph["aromatic"]) == {0, 1}
    assert len(graph["files"]) == n and len(set(graph["files"])) == n
    assert all(0 <= i < n for i in graph["seeds"])
    for mol, entries in graph["expansions"].items():
        assert 0 <= int(mol) < n
        assert [e[0] for e in entries] == sorted(e[0] for e in entries)  # REACTIONS order
        for rxn, products in entries:
            assert 0 <= rxn < len(graph["reactions"])
            assert products and all(0 <= p < n and p != int(mol) for p in products)
    assert all(0 <= r[1] < len(graph["classes"]) for r in graph["reactions"])


def test_drawings_render():
    graph = graph_once()
    for smi in graph["smiles"][::200]:
        assert mol_to_svg(smi, 300).startswith("<svg")
